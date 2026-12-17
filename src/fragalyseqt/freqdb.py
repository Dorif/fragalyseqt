# This file is part of FragalyseQt.
#
# FragalyseQt is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version.
#
# FragalyseQt is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE. See the GNU Affero General Public License
# for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with FragalyseQt. If not, see <https://www.gnu.org/licenses/>.

# Allele frequency table storage and import for forensic STR statistics.
#
# Tables are stored as JSON in ~/.local/share/fragalyseqt/freqtables/.
# Supported import format:
#   CSV/TSV — long format: marker, allele, frequency (delimiter auto-detected)
#
# All allele keys are normalised: whole numbers without .0 ("12"), microvariants
# with one decimal place ("9.3"). Lookup applies the same normalisation so
# "12.0" and "12" resolve to the same entry.

from __future__ import annotations
from csv import DictReader, Sniffer
from dataclasses import dataclass, asdict
from json import load as json_load, dump as json_dump
from os import makedirs, listdir
from os.path import isdir, join, dirname

from .mutationdb import (  # noqa: F401
    LocusMutationSpec,
    MutationRateTable,
    _atomic_write_json,
    _norm_marker_key,
    _save_imported_mutation_table,
    get_locus_mutation_spec,
    import_mutation_rates_csv,
    import_mutation_rates_fam,
    import_mutation_rates_file,
    list_mutation_rate_tables,
    load_bundled_mutation_rates,
    load_mutation_rate_table,
    parse_mutation_rate_json_data,
    parse_mutation_rates_csv_text,
    parse_mutation_rates_payload,
    parse_mutation_rates_xml_bytes,
    save_mutation_rate_table,
    update_mutation_rates_offline,
)

_TABLE_VERSION = 1
_DEFAULT_THETA = 0.01
_DEFAULT_MIN_FREQ = 0.01

STRIDER_FREQ_XML_URL = 'https://strider.online/frequencies/xml'
STRIDER_FREQ_CSV_URL = 'https://strider.online/frequencies/csv'


@dataclass
class FrequencyTable:
    name: str
    panel: str
    population: str
    markers: dict[str, dict[str, float]]
    theta: float = _DEFAULT_THETA
    min_freq: float = _DEFAULT_MIN_FREQ
    sample_sizes: dict[str, int] | None = None
    source_version: str = ''


STRIDER_SHORT_BIN = '1'
STRIDER_LONG_BIN = '99'
STRIDER_POOLED_ALLELES = frozenset({STRIDER_SHORT_BIN, STRIDER_LONG_BIN})


def _normalize_allele(v) -> str:
    try:
        f = float(v)
    except (ValueError, TypeError):
        return str(v).strip()
    return str(int(f)) if f == int(f) else str(round(f, 1))


def parse_pooled_allele(allele: str) -> tuple[str | None, float | None]:
    """Identify STRidER pooled tail-allele designations.

    Returns ``('short', bound)`` for STRidER bin ``'1'`` or ``'<X'`` tags,
    ``('long', bound)`` for STRidER bin ``'99'`` or ``'>X'`` tags, and
    ``(None, None)`` for regular named alleles.
    """
    s = _normalize_allele(allele)
    if s == STRIDER_SHORT_BIN:
        return 'short', None
    if s == STRIDER_LONG_BIN:
        return 'long', None
    if s.startswith('<'):
        rest = s[1:].strip().replace(',', '.')
        try:
            return 'short', float(rest)
        except ValueError:
            return 'short', None
    if s.startswith('>'):
        rest = s[1:].strip().replace(',', '.')
        try:
            return 'long', float(rest)
        except ValueError:
            return 'long', None
    return None, None


def is_pooled_allele(allele: str) -> bool:
    """Return True when ``allele`` is a STRidER pooled tail code (1/99/<X/>X)."""
    return parse_pooled_allele(allele)[0] is not None


def marker_allele_bounds(
        marker_freqs: dict[str, float] | None,
) -> tuple[float | None, float | None]:
    """Return ``(min_named, max_named)`` repeat numbers for a marker table,
    excluding STRidER pooled tail bins ``'1'`` and ``'99'``.
    """
    if not marker_freqs:
        return None, None
    vals: list[float] = []
    for k in marker_freqs:
        kn = _normalize_allele(k)
        if is_pooled_allele(kn):
            continue
        try:
            vals.append(float(kn))
        except ValueError:
            continue
    if not vals:
        return None, None
    return min(vals), max(vals)


def allele_compatible_with_pooled(
        allele: str,
        pooled: str,
        marker_freqs: dict[str, float] | None = None,
) -> bool:
    """Return True if ``allele`` could represent an allele inside ``pooled``.

    Used during profile comparison so a pooled designation (e.g. STRidER
    ``'1'`` or ``'<5'``) compared against a specific tail allele (e.g. ``'4'``
    when the shortest catalogued allele is ``5``) is recognised as unresolved
    rather than falsely triggering a genetic exclusion.
    """
    side, bound = parse_pooled_allele(pooled)
    if side is None:
        return False
    a_side, _ = parse_pooled_allele(allele)
    if a_side is not None:
        return a_side == side
    try:
        val = float(_normalize_allele(allele))
    except ValueError:
        return False
    if bound is None:
        min_a, max_a = marker_allele_bounds(marker_freqs)
        bound = min_a if side == 'short' else max_a
    if bound is None:
        return False
    return val < bound if side == 'short' else val > bound


def import_freq_csv(path: str, name: str, panel: str, population: str,
                    theta: float = _DEFAULT_THETA,
                    min_freq: float = _DEFAULT_MIN_FREQ) -> FrequencyTable:
    with open(path, newline='', encoding='utf-8-sig') as fh:
        sample = fh.read(4096)
        fh.seek(0)
        dialect = Sniffer().sniff(sample, delimiters=',\t;')
        reader = DictReader(fh, dialect=dialect)
        first = next(reader)
        col_map = {k.strip().lower(): k for k in first.keys()}
        for required in ('marker', 'allele', 'frequency'):
            if required not in col_map:
                raise ValueError(f"CSV missing required column: '{required}'")

        markers: dict[str, dict[str, float]] = {}

        def _add(row):
            m = row[col_map['marker']].strip()
            a = _normalize_allele(row[col_map['allele']].strip())
            f = float(row[col_map['frequency']].strip())
            if not (0.0 <= f <= 1.0):
                raise ValueError(f"Frequency {f} out of [0,1] for {m}:{a}")
            markers.setdefault(m, {})[a] = f

        _add(first)
        for row in reader:
            _add(row)

    return FrequencyTable(name=name, panel=panel, population=population,
                          markers=markers, theta=theta, min_freq=min_freq)


def import_freq_fam(path: str, name: str, panel: str = '',
                    population: str = '',
                    theta: float = _DEFAULT_THETA,
                    min_freq: float = _DEFAULT_MIN_FREQ) -> FrequencyTable:
    with open(path, encoding='utf-8', errors='replace') as fh:
        lines = [ln.rstrip('\n\r') for ln in fh]

    def _unquote(s: str) -> str:
        s = s.strip()
        if len(s) >= 2 and s[0] == '"' and s[-1] == '"':
            return s[1:-1]
        return s

    pop_name = population
    i = 0
    n = len(lines)

    while i < n:
        if lines[i].strip().startswith('#TRUE#'):
            if i + 1 < n:
                candidate = _unquote(lines[i + 1])
                if candidate and not candidate.startswith('#'):
                    pop_name = candidate
                    i += 2
                else:
                    i += 1
            else:
                i += 1
            break
        i += 1

    if not population:
        population = pop_name

    markers: dict[str, dict[str, float]] = {}

    while i < n:
        line = lines[i].strip()
        if not (line.startswith('"') and line.endswith('"') and len(line) > 2):
            i += 1
            continue

        marker_name = _unquote(line)
        i += 12

        if i >= n:
            break

        count_line = lines[i].strip()
        i += 1
        try:
            allele_count = int(count_line.split()[0])
        except (ValueError, IndexError):
            continue

        alleles: dict[str, float] = {}
        for _ in range(allele_count):
            if i + 1 >= n:
                break
            allele_key = _normalize_allele(_unquote(lines[i].strip()))
            try:
                freq = float(lines[i + 1].strip())
                alleles[allele_key] = freq
            except ValueError:
                pass
            i += 2

        if alleles:
            markers[marker_name] = alleles

    if not markers:
        raise ValueError(f"No frequency data found in {path}")

    return FrequencyTable(name=name, panel=panel, population=population,
                          markers=markers, theta=theta, min_freq=min_freq)


def import_freq_gm(path: str, name: str, panel: str = '',
                   population: str = '',
                   theta: float = _DEFAULT_THETA,
                   min_freq: float = _DEFAULT_MIN_FREQ) -> FrequencyTable:
    # Parse GeneMarker / GeneMarkerHID allele frequency table format.
    # Header section (tab-separated key/value pairs):
    #   POPULATION  <population name>
    #   PANELNAME   <panel name>
    #   VERSION     <version>
    # Followed by one or more blank/ignored lines, then marker blocks:
    #   MARKER      <marker name>
    #   <allele>    <frequency>
    #   ...
    # Blank lines or MARKER lines signal the start of the next block.
    with open(path, encoding='utf-8-sig', errors='replace') as fh:
        lines = [ln.rstrip('\r\n') for ln in fh]

    pop_name = population
    panel_name = panel

    markers: dict[str, dict[str, float]] = {}
    current_marker: str | None = None

    for line in lines:
        if not line.strip():
            continue
        parts = line.split('\t')
        key = parts[0].strip().upper()

        if key == 'POPULATION' and len(parts) >= 2:
            if not population:
                pop_name = parts[1].strip()
            continue
        if key == 'PANELNAME' and len(parts) >= 2:
            if not panel:
                panel_name = parts[1].strip()
            continue
        if key == 'VERSION':
            continue
        if key == 'MARKER' and len(parts) >= 2:
            current_marker = parts[1].strip()
            markers.setdefault(current_marker, {})
            continue
        if current_marker is None:
            continue
        if len(parts) >= 2:
            try:
                allele = _normalize_allele(parts[0].strip())
                freq = float(parts[1].strip())
            except (ValueError, TypeError):
                continue
            # GeneMarker files include a trailing "N\t<count>" line per
            # marker that records the sample size — skip any row whose
            # value is outside [0, 1] rather than treating it as an error.
            if not (0.0 <= freq <= 1.0):
                continue
            markers[current_marker][allele] = freq

    if not markers:
        raise ValueError(f"No frequency data found in {path}")

    return FrequencyTable(name=name,
                          panel=panel_name,
                          population=pop_name,
                          markers=markers,
                          theta=theta,
                          min_freq=min_freq)


def _is_gm_format(path: str) -> bool:
    # Quick probe: GeneMarker files start with a POPULATION header line.
    try:
        with open(path, encoding='utf-8-sig', errors='replace') as fh:
            first = fh.readline()
        return first.upper().startswith('POPULATION')
    except OSError:
        return False


def save_freq_table(table: FrequencyTable, path: str) -> None:
    payload = {'_version': _TABLE_VERSION}
    d = asdict(table)
    if not d.get('sample_sizes'):
        d.pop('sample_sizes', None)
    if not d.get('source_version'):
        d.pop('source_version', None)
    payload.update(d)
    _atomic_write_json(path, payload)


def load_freq_table(path: str) -> FrequencyTable:
    with open(path, encoding='utf-8') as fh:
        data = json_load(fh)
    if data.get('_version') != _TABLE_VERSION:
        raise ValueError(f"Unsupported table version in {path}")
    data.pop('_version')
    data.pop('_type', None)
    allowed = {
        'name', 'panel', 'population', 'markers',
        'theta', 'min_freq', 'sample_sizes', 'source_version',
    }
    clean = {k: v for k, v in data.items() if k in allowed}
    return FrequencyTable(**clean)


def list_freq_tables(data_dir: str) -> list[str]:
    d = join(data_dir, 'freqtables')
    if not isdir(d):
        return []
    return sorted(join(d, f) for f in listdir(d) if f.endswith('.json'))


def get_locus_min_freq(table: FrequencyTable, marker: str) -> float:
    """Return minimum allele frequency for unobserved alleles at `marker`.

    Uses STRidER / NRC II formula 5/(2N) when locus sample size N > 0 is
    recorded on the table, falling back to `table.min_freq` otherwise.
    """
    if table.sample_sizes:
        n = table.sample_sizes.get(marker)
        if n and n > 0:
            return 5.0 / (2.0 * float(n))
    return table.min_freq


def classify_allele_lookup(
        table: FrequencyTable,
        marker: str,
        allele: str,
) -> tuple[float, str]:
    """Resolve population frequency and lookup source for ``allele`` at ``marker``.

    Returns ``(frequency, source)`` where ``source`` is one of:
      - ``'exact'``        — named allele present in ``table.markers[marker]``
      - ``'pooled_short'`` — STRidER pooled ``'1'`` (``<min``) bin, bounded
                             below by the conservative floor ``get_locus_min_freq``
      - ``'pooled_long'``  — STRidER pooled ``'99'`` (``>max``) bin, bounded
                             below by the conservative floor ``get_locus_min_freq``
      - ``'min_freq'``     — unobserved allele or marker absent from table
    """
    m = table.markers.get(marker)
    floor_f = get_locus_min_freq(table, marker)
    if m is None:
        return floor_f, 'min_freq'

    a_norm = _normalize_allele(allele)
    side, _ = parse_pooled_allele(a_norm)
    if side == 'short':
        if STRIDER_SHORT_BIN in m:
            return max(float(m[STRIDER_SHORT_BIN]), floor_f), 'pooled_short'
        if a_norm in m:
            return max(float(m[a_norm]), floor_f), 'pooled_short'
        return floor_f, 'min_freq'
    if side == 'long':
        if STRIDER_LONG_BIN in m:
            return max(float(m[STRIDER_LONG_BIN]), floor_f), 'pooled_long'
        if a_norm in m:
            return max(float(m[a_norm]), floor_f), 'pooled_long'
        return floor_f, 'min_freq'

    if a_norm in m:
        return float(m[a_norm]), 'exact'

    try:
        val = float(a_norm)
    except ValueError:
        return floor_f, 'min_freq'

    min_a, max_a = marker_allele_bounds(m)
    if min_a is not None and val < min_a and STRIDER_SHORT_BIN in m:
        return max(float(m[STRIDER_SHORT_BIN]), floor_f), 'pooled_short'
    if max_a is not None and val > max_a and STRIDER_LONG_BIN in m:
        return max(float(m[STRIDER_LONG_BIN]), floor_f), 'pooled_long'
    return floor_f, 'min_freq'


def get_allele_freq(table: FrequencyTable, marker: str, allele: str) -> float:
    return classify_allele_lookup(table, marker, allele)[0]


def _safe_pop_slug(population: str) -> str:
    import re
    if population == 'Entire Database':
        return 'Combined'
    slug = re.sub(r'[^\w.-]+', '_', population.strip()).strip('._')
    return slug or 'Population'


def parse_strider_xml_bytes(
        data: bytes | str,
        populations: list[str] | set[str] | None = None,
        theta: float = _DEFAULT_THETA,
        min_freq: float = _DEFAULT_MIN_FREQ,
) -> list[FrequencyTable]:
    """Parse STRidER official XML frequency release into FrequencyTable objects.

    Each `<origin name="..." n="...">` across all `<marker>` elements becomes
    one `FrequencyTable` with per-locus `sample_sizes` recorded so that 5/(2N)
    minimum allele frequency applies automatically.
    Uses `safexml.fromstring` to reject DTD / entity expansion payloads.
    """
    from .safexml import fromstring

    root = fromstring(data)
    if root.tag != 'frequencies':
        raise ValueError(f"Unexpected STRidER XML root tag: {root.tag!r}")

    validity = (root.get('validity') or '').strip()
    created = (root.get('created_timestamp') or '').strip()
    raw_ver = validity or created
    year_tag = raw_ver[:4] if len(raw_ver) >= 4 and raw_ver[:4].isdigit() else ''
    ver_date = raw_ver[:10] if len(raw_ver) >= 10 else raw_ver

    wanted = ({p.strip() for p in populations}
              if populations is not None else None)

    by_pop: dict[str, dict[str, dict[str, float]]] = {}
    sizes_by_pop: dict[str, dict[str, int]] = {}
    pop_order: list[str] = []

    for m_elem in root.findall('marker'):
        name_elem = m_elem.find('name')
        if name_elem is None or not (name_elem.text or '').strip():
            continue
        marker = name_elem.text.strip()
        for orig in m_elem.findall('origin'):
            pop = (orig.get('name') or '').strip()
            if not pop:
                continue
            if wanted is not None and pop not in wanted:
                continue
            if pop not in by_pop:
                by_pop[pop] = {}
                sizes_by_pop[pop] = {}
                pop_order.append(pop)

            n_str = (orig.get('n') or '').strip()
            if n_str.isdigit() and int(n_str) > 0:
                sizes_by_pop[pop][marker] = int(n_str)

            alleles: dict[str, float] = {}
            for f_elem in orig.findall('frequency'):
                raw_a = (f_elem.get('allele') or '').strip()
                raw_f = (f_elem.text or '').strip().replace(',', '.')
                if not raw_a or not raw_f:
                    continue
                # STRidER uses 1 and 99 as pooled rare-allele bins (<min / >max)
                a_key = _normalize_allele(raw_a)
                val = float(raw_f)
                if not (0.0 <= val <= 1.0):
                    raise ValueError(
                        f"Frequency {val} out of [0,1] for {marker}:{a_key}")
                alleles[a_key] = val
            if alleles:
                by_pop[pop][marker] = alleles

    if not by_pop:
        raise ValueError("No frequency populations found in STRidER XML")

    # Put 'Entire Database' first when present
    if 'Entire Database' in by_pop:
        pop_order = (['Entire Database']
                     + [p for p in pop_order if p != 'Entire Database'])

    label_prefix = f"STRidER {year_tag}" if year_tag else "STRidER"
    tables: list[FrequencyTable] = []
    for pop in pop_order:
        t_name = f"{label_prefix} — {pop}"
        tables.append(FrequencyTable(
            name=t_name,
            panel='',
            population=pop,
            markers=by_pop[pop],
            theta=theta,
            min_freq=min_freq,
            sample_sizes=sizes_by_pop[pop] or None,
            source_version=ver_date,
        ))
    return tables


def import_strider_xml(
        path: str,
        populations: list[str] | set[str] | None = None,
        theta: float = _DEFAULT_THETA,
        min_freq: float = _DEFAULT_MIN_FREQ,
) -> list[FrequencyTable]:
    with open(path, 'rb') as fh:
        data = fh.read()
    return parse_strider_xml_bytes(data, populations=populations,
                                   theta=theta, min_freq=min_freq)


def parse_strider_csv_text(
        text: str,
        source_version: str = '',
        populations: list[str] | set[str] | None = None,
        theta: float = _DEFAULT_THETA,
        min_freq: float = _DEFAULT_MIN_FREQ,
) -> list[FrequencyTable]:
    """Parse STRidER official multi-block CSV matrix into FrequencyTable list.

    STRidER CSV blocks repeat per marker:
      Line 1: <MARKER>,,,...
      Line 2: Allele,Entire Database,Africa,America,Asia,Europe,AUSTRIA,...
      Line 3: ,17479,1243,1000,...   (sample size N per origin)
      Lines 4+: <allele>,"0,001058",...  (European comma decimal)
    """
    from csv import reader as csv_reader
    from io import StringIO

    rows = list(csv_reader(StringIO(text)))
    wanted = ({p.strip() for p in populations}
              if populations is not None else None)

    by_pop: dict[str, dict[str, dict[str, float]]] = {}
    sizes_by_pop: dict[str, dict[str, int]] = {}
    pop_order: list[str] = []

    i = 0
    n_rows = len(rows)
    while i < n_rows:
        row = rows[i]
        if not row or not any(c.strip() for c in row):
            i += 1
            continue
        first = row[0].strip()
        non_empty_rest = [c.strip() for c in row[1:] if c.strip()]
        # Marker header row: marker name in col 0, all other cols empty,
        # followed by an 'Allele,...' header row.
        if (first and not non_empty_rest and i + 1 < n_rows
                and rows[i + 1] and rows[i + 1][0].strip().lower() == 'allele'):
            marker = first
            hdr = [c.strip() for c in rows[i + 1]]
            origins = hdr[1:]
            i += 2
            # Optional sample-size row: empty col 0, integer sample counts
            if i < n_rows and rows[i] and rows[i][0].strip() == '':
                size_row = rows[i]
                for col_idx, pop in enumerate(origins, start=1):
                    if not pop or (wanted is not None and pop not in wanted):
                        continue
                    if pop not in by_pop:
                        by_pop[pop] = {}
                        sizes_by_pop[pop] = {}
                        pop_order.append(pop)
                    if col_idx < len(size_row):
                        raw_n = size_row[col_idx].strip()
                        if raw_n.isdigit() and int(raw_n) > 0:
                            sizes_by_pop[pop][marker] = int(raw_n)
                i += 1
            else:
                for pop in origins:
                    if not pop or (wanted is not None and pop not in wanted):
                        continue
                    if pop not in by_pop:
                        by_pop[pop] = {}
                        sizes_by_pop[pop] = {}
                        pop_order.append(pop)

            while i < n_rows:
                arow = rows[i]
                if not arow or not any(c.strip() for c in arow):
                    i += 1
                    break
                c0 = arow[0].strip()
                rest_non_empty = [c.strip() for c in arow[1:] if c.strip()]
                if (c0 and not rest_non_empty and i + 1 < n_rows
                        and rows[i + 1]
                        and rows[i + 1][0].strip().lower() == 'allele'):
                    break
                a_key = _normalize_allele(c0.replace(',', '.'))
                for col_idx, pop in enumerate(origins, start=1):
                    if not pop or (wanted is not None and pop not in wanted):
                        continue
                    if col_idx >= len(arow):
                        continue
                    cell = arow[col_idx].strip().replace(',', '.')
                    if not cell:
                        continue
                    val = float(cell)
                    if not (0.0 <= val <= 1.0):
                        raise ValueError(
                            f"Frequency {val} out of [0,1] for {marker}:{a_key}")
                    by_pop[pop].setdefault(marker, {})[a_key] = val
                i += 1
            continue
        i += 1

    if not by_pop:
        raise ValueError("No STRidER matrix frequency blocks found in CSV")

    if 'Entire Database' in by_pop:
        pop_order = (['Entire Database']
                     + [p for p in pop_order if p != 'Entire Database'])

    year_tag = (source_version[:4]
                if len(source_version) >= 4 and source_version[:4].isdigit()
                else '')
    label_prefix = f"STRidER {year_tag}" if year_tag else "STRidER"
    tables: list[FrequencyTable] = []
    for pop in pop_order:
        if not by_pop[pop]:
            continue
        tables.append(FrequencyTable(
            name=f"{label_prefix} — {pop}",
            panel='',
            population=pop,
            markers=by_pop[pop],
            theta=theta,
            min_freq=min_freq,
            sample_sizes=sizes_by_pop[pop] or None,
            source_version=source_version,
        ))
    return tables


def _is_strider_csv(path: str) -> bool:
    try:
        with open(path, encoding='utf-8-sig', errors='replace') as fh:
            lines = [fh.readline() for _ in range(4)]
        if len(lines) < 2:
            return False
        return 'entire database' in lines[1].lower() and 'allele' in lines[1].lower()
    except OSError:
        return False


def import_strider_csv(
        path: str,
        populations: list[str] | set[str] | None = None,
        theta: float = _DEFAULT_THETA,
        min_freq: float = _DEFAULT_MIN_FREQ,
) -> list[FrequencyTable]:
    import re
    from os.path import basename
    m = re.search(r'(\d{4}-\d{2}-\d{2}|\d{4})', basename(path))
    ver = m.group(1) if m else ''
    with open(path, encoding='utf-8-sig') as fh:
        text = fh.read()
    return parse_strider_csv_text(text, source_version=ver,
                                  populations=populations,
                                  theta=theta, min_freq=min_freq)


def save_strider_tables(tables: list[FrequencyTable],
                        freqtables_dir: str) -> list[str]:
    """Save parsed STRidER FrequencyTables into `freqtables_dir`.

    Preserves the canonical filename `STRidER_<YEAR>_Combined.json` for
    'Entire Database' (and updates `_DEFAULT_TABLE_NAME`-compatible files cleanly
    when an existing STRidER Combined table is present) so default selection
    and user tables stay tidy.
    """
    makedirs(freqtables_dir, exist_ok=True)
    saved_paths: list[str] = []
    for t in tables:
        yr = (t.source_version[:4]
              if t.source_version and t.source_version[:4].isdigit()
              else '')
        slug = _safe_pop_slug(t.population)
        prefix = f"STRidER_{yr}" if yr else "STRidER"
        fname = f"{prefix}_{slug}.json"
        dest = join(freqtables_dir, fname)
        save_freq_table(t, dest)
        saved_paths.append(dest)
    return saved_paths


_MAX_DOWNLOAD_BYTES = 50 * 1024 * 1024  # 50 MiB safety cap for remote tables
_ALLOWED_URL_SCHEMES = frozenset({'http', 'https'})


def _fetch_http_bytes(
        url: str,
        *,
        timeout: float = 25.0,
        max_bytes: int = _MAX_DOWNLOAD_BYTES,
) -> bytes:
    """Download remote table bytes over HTTP(S) with scheme & size guards."""
    from urllib.parse import urlparse
    from urllib.request import Request, urlopen

    parsed = urlparse(url)
    scheme = (parsed.scheme or '').lower()
    if scheme not in _ALLOWED_URL_SCHEMES or not parsed.netloc:
        raise ValueError(
            f"Unsupported URL {url!r}: only http:// and https:// URLs are "
            "allowed."
        )
    req = Request(url, headers={'User-Agent': 'FragalyseQt-STRidER-Updater/1.0'})
    with urlopen(req, timeout=timeout) as resp:  # noqa: S310
        final_url = resp.geturl() if hasattr(resp, 'geturl') else url
        if final_url:
            final_scheme = (urlparse(final_url).scheme or '').lower()
            if final_scheme not in _ALLOWED_URL_SCHEMES:
                raise ValueError(
                    f"Disallowed redirect scheme {final_scheme!r} from {url!r}"
                )
        payload = resp.read(max_bytes + 1)
    if len(payload) > max_bytes:
        raise ValueError(
            f"Response from {url} exceeds maximum allowed size "
            f"({max_bytes} bytes)"
        )
    if not payload:
        raise ValueError(f"Empty response from {url}")
    return payload


def update_strider_online(
        freqtables_dir: str,
        url: str = STRIDER_FREQ_XML_URL,
        populations: list[str] | set[str] | None = None,
        timeout: float = 25.0,
) -> list[FrequencyTable]:
    """Download STRidER XML (or CSV) release from `url` and save tables."""
    payload = _fetch_http_bytes(url, timeout=timeout)

    stripped = payload.lstrip()
    if stripped.startswith(b'<'):
        tables = parse_strider_xml_bytes(payload, populations=populations)
    else:
        tables = parse_strider_csv_text(
            payload.decode('utf-8-sig'), populations=populations)
    save_strider_tables(tables, freqtables_dir)
    return tables


def update_strider_offline(
        path: str,
        freqtables_dir: str,
        populations: list[str] | set[str] | None = None,
) -> list[FrequencyTable]:
    """Import STRidER XML or CSV release from a local file into `freqtables_dir`."""
    low = path.lower()
    if low.endswith('.xml'):
        tables = import_strider_xml(path, populations=populations)
    elif low.endswith('.csv') and _is_strider_csv(path):
        tables = import_strider_csv(path, populations=populations)
    else:
        # Probe first non-whitespace byte in case extension is non-standard
        with open(path, 'rb') as fh:
            head = fh.read(256).lstrip()
        if head.startswith(b'<'):
            tables = import_strider_xml(path, populations=populations)
        else:
            tables = import_strider_csv(path, populations=populations)
    save_strider_tables(tables, freqtables_dir)
    return tables
