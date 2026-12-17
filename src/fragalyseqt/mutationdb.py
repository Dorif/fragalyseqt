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

"""Per-locus STR mutation rate tables: storage, lookup, and local importers.

Supports bundled JSON tables, Familias ``.fam`` files, CSV/TSV, and XML
mutation rate definitions.  Public symbols are re-exported from
``fragalyseqt.freqdb`` for backwards compatibility.
"""

from __future__ import annotations

from csv import DictReader
from dataclasses import dataclass
from io import StringIO
from json import dump as json_dump, load as json_load, loads as json_loads
from os import listdir, makedirs, replace as os_replace, unlink
from os.path import dirname, isdir, join
import re
from tempfile import NamedTemporaryFile

from .safexml import fromstring as _xml_fromstring

_TABLE_VERSION = 1


@dataclass
class LocusMutationSpec:
    rate: float
    female_rate: float | None = None
    male_rate: float | None = None
    range: float = 0.1
    rate2: float = 1e-5
    source: str = ''
    mutations: int | None = None
    meioses: int | None = None


@dataclass
class MutationRateTable:
    name: str
    markers: dict[str, LocusMutationSpec]
    source: str = ''
    version: str = ''
    default_range: float = 0.1
    default_rate2: float = 1e-5
    sources: list[dict[str, str]] | None = None


def _norm_marker_key(name: str) -> str:
    return name.strip().lower().replace(' ', '_').replace('-', '_')


def _atomic_write_json(path: str, payload: dict) -> None:
    """Write *payload* to *path* atomically via a same-directory temp file."""
    parent = dirname(path) or '.'
    makedirs(parent, exist_ok=True)
    tmp_path = None
    try:
        with NamedTemporaryFile(
            mode='w', encoding='utf-8', dir=parent,
            prefix='.tmp_', suffix='.json', delete=False,
        ) as fh:
            tmp_path = fh.name
            json_dump(payload, fh, indent=2, ensure_ascii=False)
            fh.flush()
        os_replace(tmp_path, path)
        tmp_path = None
    finally:
        if tmp_path is not None:
            try:
                unlink(tmp_path)
            except OSError:
                pass


def save_mutation_rate_table(table: MutationRateTable, path: str) -> None:
    makedirs(dirname(path) or '.', exist_ok=True)
    markers_out = {}
    for m, spec in sorted(table.markers.items()):
        entry: dict[str, object] = {'rate': float(spec.rate)}
        if spec.female_rate is not None:
            entry['female_rate'] = float(spec.female_rate)
        if spec.male_rate is not None:
            entry['male_rate'] = float(spec.male_rate)
        if spec.mutations is not None:
            entry['mutations'] = int(spec.mutations)
        if spec.meioses is not None:
            entry['meioses'] = int(spec.meioses)
        entry['range'] = float(spec.range)
        entry['rate2'] = float(spec.rate2)
        if spec.source:
            entry['source'] = str(spec.source)
        markers_out[m] = entry
    payload: dict[str, object] = {
        '_version': _TABLE_VERSION,
        '_type': 'mutation_rates',
        'name': table.name,
        'source': table.source,
        'version': table.version,
        'default_range': float(table.default_range),
        'default_rate2': float(table.default_rate2),
        'markers': markers_out,
    }
    if table.sources:
        payload['sources'] = table.sources
    _atomic_write_json(path, payload)


def parse_mutation_rate_json_data(
        data: dict,
        fallback_name: str = 'Mutation Rates',
) -> MutationRateTable:
    if data.get('_version', _TABLE_VERSION) != _TABLE_VERSION:
        raise ValueError("Unsupported mutation rate table version")
    def_range = float(data.get('default_range', 0.1))
    def_rate2 = float(data.get('default_rate2', 1e-5))
    raw_markers = data.get('markers')
    if not isinstance(raw_markers, dict) or not raw_markers:
        raise ValueError("Mutation rate JSON contains no 'markers' mapping")

    markers: dict[str, LocusMutationSpec] = {}
    for m, val in raw_markers.items():
        m_clean = str(m).strip()
        if not m_clean:
            continue
        if isinstance(val, (int, float)):
            rate = float(val)
            if not (0.0 <= rate < 1.0):
                raise ValueError(f"Invalid mutation rate {rate} for {m_clean}")
            markers[m_clean] = LocusMutationSpec(
                rate=rate, range=def_range, rate2=def_rate2)
        elif isinstance(val, dict):
            f_raw = val.get('female_rate')
            m_raw = val.get('male_rate')
            f_rate = float(f_raw) if f_raw is not None else None
            m_rate = float(m_raw) if m_raw is not None else None
            if 'rate' in val and val['rate'] is not None:
                rate = float(val['rate'])
            elif f_rate is not None and m_rate is not None:
                rate = 0.5 * (f_rate + m_rate)
            elif f_rate is not None:
                rate = f_rate
            elif m_rate is not None:
                rate = m_rate
            else:
                raise ValueError(
                    f"Marker {m_clean} in mutation rate JSON has no rate")
            if not (0.0 <= rate < 1.0):
                raise ValueError(f"Invalid mutation rate {rate} for {m_clean}")
            rng = float(val.get('range', def_range))
            r2 = float(val.get('rate2', def_rate2))
            mut_raw = val.get('mutations')
            mei_raw = val.get('meioses')
            markers[m_clean] = LocusMutationSpec(
                rate=rate,
                female_rate=f_rate,
                male_rate=m_rate,
                range=rng,
                rate2=r2,
                source=str(val.get('source') or ''),
                mutations=int(mut_raw) if mut_raw is not None else None,
                meioses=int(mei_raw) if mei_raw is not None else None,
            )
    if not markers:
        raise ValueError("No valid locus mutation rates parsed from JSON")
    raw_sources = data.get('sources')
    sources = (
        [dict(s) for s in raw_sources if isinstance(s, dict)]
        if isinstance(raw_sources, list) and raw_sources else None
    )
    return MutationRateTable(
        name=str(data.get('name') or fallback_name).strip(),
        markers=markers,
        source=str(data.get('source') or ''),
        version=str(data.get('version') or ''),
        default_range=def_range,
        default_rate2=def_rate2,
        sources=sources,
    )


def load_mutation_rate_table(path: str) -> MutationRateTable:
    with open(path, encoding='utf-8') as fh:
        data = json_load(fh)
    return parse_mutation_rate_json_data(data)


def list_mutation_rate_tables(mutationrates_dir: str) -> list[str]:
    if not isdir(mutationrates_dir):
        return []
    return sorted(
        join(mutationrates_dir, f)
        for f in listdir(mutationrates_dir)
        if f.endswith('.json')
    )


def load_bundled_mutation_rates() -> MutationRateTable:
    bundled = join(
        dirname(__file__),
        'mutationrates',
        'AABB_2025_Literature_Autosomal_STR.json',
    )
    return load_mutation_rate_table(bundled)


def get_locus_mutation_spec(
        table: MutationRateTable | None,
        marker: str,
) -> LocusMutationSpec | None:
    if table is None:
        return None
    if marker in table.markers:
        return table.markers[marker]
    target = _norm_marker_key(marker)
    for k, spec in table.markers.items():
        if _norm_marker_key(k) == target:
            return spec
    return None


def parse_mutation_rates_csv_text(
        text: str,
        name: str = 'Imported Mutation Rates',
        source: str = '',
        version: str = '',
) -> MutationRateTable:
    """Parse locus mutation rates from CSV or TSV text.

    Accepts columns for marker (`marker`/`locus`/`system`) and either a
    combined `rate`/`mutation_rate`/`mu` column or sex-specific
    `female_rate`/`maternal_rate` and `male_rate`/`paternal_rate` columns
    (optionally `range` and `rate2`). Supports dot or comma decimals and
    percentage values if the header indicates `%`.
    """
    lines = [
        ln for ln in text.splitlines()
        if ln.strip() and not ln.lstrip().startswith('#')
    ]
    if not lines:
        raise ValueError("Empty mutation rate CSV/TSV")
    first = lines[0]
    if '\t' in first:
        delim = '\t'
    elif ';' in first and ',' in first:
        delim = ';'
    elif ';' in first:
        delim = ';'
    else:
        delim = ','

    reader = DictReader(StringIO('\n'.join(lines)), delimiter=delim)
    if not reader.fieldnames:
        raise ValueError("Missing header row in mutation rate CSV/TSV")

    col_map = {
        c.strip().lower().replace(' ', '_'): c
        for c in reader.fieldnames if c
    }

    def _pick(*candidates: str) -> str | None:
        for cand in candidates:
            if cand in col_map:
                return col_map[cand]
        return None

    m_col = _pick('marker', 'locus', 'system', 'str', 'name')
    r_col = _pick(
        'rate', 'mutation_rate', 'mu', 'combined_rate',
        'overall_rate', 'average_rate', 'total_rate',
    )
    f_col = _pick('female_rate', 'maternal_rate', 'female', 'maternal', 'mu_female')
    male_col = _pick('male_rate', 'paternal_rate', 'male', 'paternal', 'mu_male')
    rng_col = _pick('range', 'mutation_range', 'step_range')
    r2_col = _pick('rate2', 'microvariant_rate', 'noninteger_rate')

    if m_col is None or (r_col is None and f_col is None and male_col is None):
        raise ValueError(
            "Mutation rate CSV/TSV requires a marker/locus column and a "
            "rate (or female_rate / male_rate) column")

    def _num(raw: str | None, col_name: str | None) -> float | None:
        if raw is None:
            return None
        s = raw.strip()
        if not s or s in ('-', 'NA', 'N/A', 'nan', 'None'):
            return None
        is_pct = s.endswith('%') or (col_name is not None and '%' in col_name)
        s = s.rstrip('%').strip().replace(',', '.')
        val = float(s)
        if is_pct:
            val /= 100.0
        return val

    markers: dict[str, LocusMutationSpec] = {}
    for row in reader:
        marker = (row.get(m_col) or '').strip()
        if not marker:
            continue
        f_val = _num(row.get(f_col), f_col) if f_col else None
        m_val = _num(row.get(male_col), male_col) if male_col else None
        r_val = _num(row.get(r_col), r_col) if r_col else None

        if r_val is None:
            if f_val is not None and m_val is not None:
                r_val = 0.5 * (f_val + m_val)
            elif f_val is not None:
                r_val = f_val
            elif m_val is not None:
                r_val = m_val
        if r_val is None:
            continue
        if not (0.0 <= r_val < 1.0):
            raise ValueError(f"Mutation rate out of [0, 1) for {marker}: {r_val}")
        rng_val = _num(row.get(rng_col), rng_col) if rng_col else None
        r2_val = _num(row.get(r2_col), r2_col) if r2_col else None
        markers[marker] = LocusMutationSpec(
            rate=r_val,
            female_rate=f_val,
            male_rate=m_val,
            range=rng_val if rng_val is not None else 0.1,
            rate2=r2_val if r2_val is not None else 1e-5,
        )

    if not markers:
        raise ValueError("No valid mutation rate rows found in CSV/TSV")
    return MutationRateTable(
        name=name.strip() or 'Imported Mutation Rates',
        markers=markers,
        source=source,
        version=version,
    )


def import_mutation_rates_csv(
        path: str,
        name: str,
        source: str = '',
        version: str = '',
) -> MutationRateTable:
    with open(path, encoding='utf-8-sig') as fh:
        text = fh.read()
    return parse_mutation_rates_csv_text(
        text, name=name, source=source, version=version)


def import_mutation_rates_fam(
        path: str,
        name: str = '',
) -> MutationRateTable:
    """Extract per-locus mutation rate parameters from a Familias `.fam` file.

    In Familias `.fam` General DNA Data blocks, each marker has a 12-line
    header before the allele count line:
      [0] female mutation rate
      [1] male mutation rate
      [2] female mutation model
      [3] male mutation model
      [4] max alleles
      [5] female mutation range
      [6] male mutation range
      [7] female rate2 (non-integer / microvariant mutation rate)
      [8] male rate2
      [9..11] silent allele flags
    """
    raw = None
    for enc in ('utf-8-sig', 'cp1252', 'latin-1'):
        try:
            with open(path, encoding=enc) as fh:
                raw = fh.read()
            break
        except UnicodeDecodeError:
            continue
    if not raw or not raw.strip():
        raise ValueError(f"Empty or unreadable .fam file: {path}")

    lines = [ln.strip() for ln in raw.splitlines()]
    n = len(lines)

    def _unquote(s: str) -> str:
        if len(s) >= 2 and s[0] == '"' and s[-1] == '"':
            return s[1:-1]
        return s

    idx = 0
    pop_in_file = ''
    while idx < n:
        if lines[idx] == '"General DNA Data"':
            idx += 1
            if idx < n and lines[idx].startswith('"'):
                pop_in_file = _unquote(lines[idx])
                idx += 1
            while idx < n and not lines[idx].startswith('"'):
                idx += 1
            break
        if lines[idx].startswith('#TRUE#'):
            idx += 1
            if idx < n:
                candidate = _unquote(lines[idx])
                if candidate and not candidate.startswith('#'):
                    pop_in_file = candidate
                    idx += 1
            break
        idx += 1
    else:
        raise ValueError(
            f'No Familias DNA marker section found in {path}'
        )

    markers: dict[str, LocusMutationSpec] = {}
    while idx < n:
        line = lines[idx]
        if not line:
            idx += 1
            continue
        if not line.startswith('"'):
            break
        marker_name = _unquote(line).strip()
        if marker_name.startswith('[') and marker_name.endswith(']'):
            break
        if idx + 12 >= n:
            break

        hdr = lines[idx + 1:idx + 12]
        try:
            f_rate = float(hdr[0])
            m_rate = float(hdr[1])
            f_range = float(hdr[5])
            m_range = float(hdr[6])
            f_rate2 = float(hdr[7])
            m_rate2 = float(hdr[8])
        except ValueError:
            break

        count_line = lines[idx + 12]
        idx += 13
        try:
            n_alleles = int(count_line.split()[0])
        except (ValueError, IndexError) as exc:
            raise ValueError(
                f"Expected allele count for marker {marker_name!r}, "
                f"got {count_line!r}") from exc

        if idx + 2 * n_alleles > n:
            raise ValueError(f"Truncated allele block for {marker_name!r}")
        idx += 2 * n_alleles

        if marker_name:
            rate = 0.5 * (f_rate + m_rate)
            rng = (
                0.5 * (f_range + m_range)
                if (f_range > 0 and m_range > 0)
                else max(f_range, m_range, 0.1)
            )
            r2 = (
                0.5 * (f_rate2 + m_rate2)
                if (f_rate2 >= 0 and m_rate2 >= 0)
                else 1e-5
            )
            markers[marker_name] = LocusMutationSpec(
                rate=rate,
                female_rate=f_rate,
                male_rate=m_rate,
                range=rng,
                rate2=r2,
            )

    if not markers:
        raise ValueError(f"No locus mutation rates found in {path}")

    table_name = (name or '').strip() or (
        f"Familias — {pop_in_file} Mutation Rates"
        if pop_in_file else "Familias Mutation Rates"
    )
    return MutationRateTable(
        name=table_name,
        markers=markers,
        source=f"Familias ({pop_in_file})" if pop_in_file else "Familias .fam",
    )


def parse_mutation_rates_xml_bytes(
        data: bytes | str,
        name: str = 'STRidER Mutation Rates',
) -> MutationRateTable:
    """Parse XML mutation rate tables (supports `<mutation_rates>` or `<markers>`)."""
    root = _xml_fromstring(data)
    t_name = (root.get('name') or name).strip()
    source = (root.get('source') or 'STRidER').strip()
    version = (root.get('version') or root.get('validity') or '').strip()
    markers: dict[str, LocusMutationSpec] = {}

    for elem in root.findall('.//marker') + root.findall('.//locus'):
        m_name = (elem.get('name') or '').strip()
        if not m_name:
            n_el = elem.find('name')
            if n_el is not None and n_el.text:
                m_name = n_el.text.strip()
        if not m_name:
            continue

        def _attr_or_child(tag: str, _elem=elem) -> float | None:
            v = _elem.get(tag)
            if v is None:
                ch = _elem.find(tag)
                if ch is not None and ch.text:
                    v = ch.text
            if v is None or not str(v).strip():
                return None
            return float(str(v).strip().replace(',', '.'))

        r = _attr_or_child('rate')
        fr = _attr_or_child('female_rate')
        mr = _attr_or_child('male_rate')
        if r is None:
            if fr is not None and mr is not None:
                r = 0.5 * (fr + mr)
            elif fr is not None:
                r = fr
            elif mr is not None:
                r = mr
        if r is None or not (0.0 <= r < 1.0):
            continue
        rng = _attr_or_child('range')
        r2 = _attr_or_child('rate2')
        markers[m_name] = LocusMutationSpec(
            rate=r,
            female_rate=fr,
            male_rate=mr,
            range=rng if rng is not None else 0.1,
            rate2=r2 if r2 is not None else 1e-5,
        )

    if not markers:
        raise ValueError("No valid locus mutation rates found in XML")
    return MutationRateTable(
        name=t_name,
        markers=markers,
        source=source,
        version=version,
    )


def parse_mutation_rates_payload(
        payload: bytes,
        name: str = 'Imported Mutation Rates',
        filename_hint: str = '',
) -> MutationRateTable:
    """Auto-detect and parse JSON, Familias .fam, XML, or CSV/TSV mutation rates."""
    low_hint = (filename_hint or '').lower()
    stripped = payload.lstrip()
    if low_hint.endswith('.fam') or b'"General DNA Data"' in payload[:4096]:
        with NamedTemporaryFile(suffix='.fam', delete=False) as tmp:
            tmp.write(payload)
            tmp_path = tmp.name
        try:
            return import_mutation_rates_fam(tmp_path, name=name)
        finally:
            try:
                unlink(tmp_path)
            except OSError:
                pass
    if stripped.startswith(b'{'):
        data = json_loads(payload.decode('utf-8-sig'))
        t = parse_mutation_rate_json_data(data, fallback_name=name)
        if name and name != 'Imported Mutation Rates' and not data.get('name'):
            t.name = name
        return t
    if stripped.startswith(b'<'):
        return parse_mutation_rates_xml_bytes(payload, name=name)
    text = payload.decode('utf-8-sig')
    return parse_mutation_rates_csv_text(text, name=name)


def import_mutation_rates_file(
        path: str,
        name: str = '',
) -> MutationRateTable:
    low = path.lower()
    if low.endswith('.fam'):
        return import_mutation_rates_fam(path, name=name)
    with open(path, 'rb') as fh:
        payload = fh.read()
    fallback = (name or '').strip() or 'Imported Mutation Rates'
    t = parse_mutation_rates_payload(payload, name=fallback, filename_hint=path)
    if (name or '').strip():
        t.name = name.strip()
    return t


def _save_imported_mutation_table(
        table: MutationRateTable,
        mutationrates_dir: str,
) -> str:
    makedirs(mutationrates_dir, exist_ok=True)
    slug = (
        re.sub(r'[^\w.-]+', '_', table.name.strip()).strip('._')
        or 'MutationRates'
    )
    dest = join(mutationrates_dir, f"{slug}.json")
    save_mutation_rate_table(table, dest)
    return dest


def update_mutation_rates_offline(
        path: str,
        mutationrates_dir: str,
        name: str = '',
) -> MutationRateTable:
    table = import_mutation_rates_file(path, name=name)
    _save_imported_mutation_table(table, mutationrates_dir)
    return table
