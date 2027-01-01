# FragalyseQt

<img src="FragalyseQt.png" width="100" height="100">

## What's this?

FragalyseQt is a cross-platform, CE-instrument-independent desktop application for capillary
electrophoresis fragment analysis data processing — including **forensic STR genotyping**,
**MLPA copy-number analysis**, and **QF-PCR prenatal aneuploidy screening**.

<img src="FragalyseQt_current_interface.png">

## Features

- **Multi-dye CE signal processing**: Supports assays with up to 8 simultaneous dye channels
  (including automatic channel 5/6 dye-label correction for Promega J6 dye-set runs such as
  PowerPlex Fusion 6C in both `.fsa` and `.hid` files), selective channel hiding, non-Latin run
  names, and tolerant parsing of damaged files. Optional baseline correction and denoising are
  available for noisy or crowded electropherograms. Peaks are refined to sub-datapoint precision
  with Gaussian-flank recovery for saturated (off-scale) peaks, and peak areas are calculated
  under a Gaussian peak model.
- **Automatic cross-channel pull-up / pull-down filtering**: Multi-channel runs automatically
  undergo model-based spectral bleed-through analysis (Goor et al. 2021 LMS + quadratic
  regression) with a built-in two-stage LoG/Ricker peak-shape guard. Pure pull-up artifacts are
  suppressed and partial pull-up / pull-down peak heights (and Gaussian peak areas) are corrected
  before stutter filtering and analytical-threshold allele calling. Every peak table, CSV export,
  saved session database record, and SOAP `PeakRecord` exposes a unified binary `SPU` (`0`/`1`)
  flag (`1` for confirmed pull-up/pull-down, `0` otherwise).
- **Robust sizing & ILS alignment**: Supports Linear, Cubic, and 5th-degree splines, LSQ-weighted
  splines (1st–5th order), pure LSQ sizing, and Global/Local Southern sizing
  (doi: 10.1016/0003-2697(79)90235-5). Automatic ILS ladder alignment handles degraded runs via
  satellite/blob peak filtering, ratio-of-ratios monotonicity checks, relative-spacing consensus
  matching, and Needleman-Wunsch global alignment with back-extrapolation; saturated ladder peaks
  (> 32 000 RFU) are excluded automatically.
- **Custom size standards**: Add standards manually (`Ctrl+Shift+A`) across DATA1–4
  (Blue/Green/Yellow/Red) and extended channels DATA105–108 (Orange/Purple/Aqua/Brown), or import
  them from GeneMapper/HID `SizeStandardContainer` XML or FragalyseQt `<Ladder>` XML files.
- **Panel-based allele calling & stutter filtering**: Import panel definitions from GeneMapper
  (`*_Panel*.txt` with optional `*_Bins*.txt` and `*_Stutter*.txt`), GeneMarker (`.xml`), and
  NCBI OSIRIS LadderInfo XML (`<KitData>`). Sized peaks are automatically assigned allele
  designations (with virtual-allele flags retained internally and clean labels displayed without
  `*` suffixes) or marked `OL` (off-ladder). Stutter filtering is applied automatically when the
  loaded panel includes stutter ratios, supporting multiple minus/plus bp-window rules per locus
  (e.g. PowerPlex Fusion 6C −4/−2 bp stutters) and allowing locus off-ladder (`MARKER:OL`) peaks
  to act as stutter parents (NCBI OSIRIS panels do not include stutter ratios). Configurable
  **Min. allele height** (default 100 RFU) and **Min. homozygote height** (default 200 RFU)
  thresholds suppress low-signal allele calls without affecting peak detection or ILS labelling.
- **Forensic STR comparison & statistics**: Compare single-source STR profiles for **identity**
  (RMP / LR) and **kinship** (`Ctrl+Shift+M`) with flexible hypothesis testing (H1 vs H2,
  allowing arbitrary relationship pairs as well as testing against Unrelated), subpopulation
  θ (F_ST) correction with an empirical/small-population estimator, mutation rate
  modelling (bundled literature table plus Stepwise Mutation Model fallback), and CSV / PDF
  report export.
- **Reference profile databases & search**: Store known-donor and casework genotypes in separate
  SQLite databases (`casework.db` and `refprofiles.db`), import profiles from CODIS XML, and
  search profiles across both databases (`Ctrl+Shift+F`).
- **Sessions & settings profiles**: Save and restore full multi-tab workspaces (`Ctrl+Shift+S` /
  `Ctrl+Shift+O`) with source-file integrity verification (MD5, SHA-1, SHA-256, SHA-3/256) and
  read-only fallback if source files move or change. Reusable analysis parameter presets can be
  saved via the **Settings profile** selector on the control panel.
- **Flexible export**: Export per-tab or whole-session peak tables to CSV (`Ctrl+E`,
  `Ctrl+Shift+E`, always including the unified `SPU` column and adding `Saturated` when
  applicable), export internal analysis data for ABI 3500 and SeqStudio files (`Ctrl+I`),
  and export schema-valid **CODIS CMF 3.2**, **CODIS CMF 3.3**, **CODIS Rapid Import CMF**,
  and **DDEM 0.9** XML files (`Ctrl+Shift+C`, automatically omitting `OL`/`?` calls).
- **Built-in SOAP 1.1 API**: Integrate with LIMS and laboratory web tools over local HTTP
  (**Settings → SOAP API**).
- **Non-destructive & multilingual**: Source run files are never modified. The interface
  auto-detects the system locale and supports 8 languages: English, Russian, Ukrainian, Romanian,
  French, Bulgarian, German, and Chinese.

## Supported file formats

- **ABIF (`.fsa`, `.hid`)**: Full analysis, sizing, allele calling, and export support.
- **Nanophore-05 (`.frf`)**: Experimental viewing support (not recommended for sizing).

Patches adding support for additional CE file formats are welcome.

## Typical use cases

FragalyseQt is suitable for capillary electrophoresis troubleshooting, peak detection, fragment
sizing, and panel-based genotyping — including **forensic STR genotyping** (PowerPlex,
GlobalFiler, Investigator, etc.), **MLPA copy-number analysis**, and **QF-PCR prenatal aneuploidy
screening**.

Because FragalyseQt analyses raw capillary electrophoresis traces, peak areas can deviate from
true values when peaks are crowded (for example, in TP-PCR or allelic ladders). In such cases,
enable **Baseline correction and denoising**.

FragalyseQt never modifies the original FSA, HID, or FRF files. To retain or share results, save
a session to the local database (`Ctrl+Shift+S`), store genotypes in the reference database
(`Ctrl+Shift+R`), or export to CSV, CODIS/DDEM XML, or PDF reports.

## Installation

### Installation from PyPI

Install FragalyseQt with one supported Qt binding (`pyqt6`, `pyqt5`, or `pyside6`):

```bash
python -m pip install "fragalyseqt[pyqt6]"
fragalyseqt
```

### Installation from pre-built packages

Pre-built DEB, RPM, and Arch Linux packages are available on the
[releases page](https://github.com/Dorif/fragalyseqt/releases).

#### DEB (Debian, Ubuntu 22.04+, Linux Mint and derivatives)

Download the `.deb` file and install it with `apt`:

```bash
sudo apt install ./fragalyseqt_0.5.4-1_all.deb
```

This resolves and installs all dependencies automatically. A single architecture-independent
package covers Ubuntu 22.04 and later. On Ubuntu 20.04 the archive libraries are too old for this
version — install via `pip` in a virtual environment instead.

#### RPM (Fedora, RHEL 8+ and derivatives, openSUSE Tumbleweed/Slowroll, Alt Linux)

On Fedora/RHEL derivatives, enable the EPEL repository for your distro first.

The same `fragalyseqt-0.5.4-1.noarch.rpm` installs on Fedora, RHEL, and openSUSE:

```bash
# Fedora / RHEL 9+
sudo dnf install -y ./fragalyseqt-0.5.4-1.noarch.rpm

# RHEL / CentOS 8
sudo yum install -y ./fragalyseqt-0.5.4-1.noarch.rpm

# openSUSE Tumbleweed / Slowroll
sudo zypper install -y ./fragalyseqt-0.5.4-1.noarch.rpm
```

Alt Linux has a dedicated package:

```bash
sudo apt-get install -y ./fragalyseqt-0.5.4-1.altlinux.noarch.rpm
```

Alt Linux does not package Biopython, so the package installs it from PyPI during installation to
stay architecture-independent. Internet access is therefore needed when installing on Alt Linux;
if PyPI is unreachable, the installer prints the command to run manually.

#### Arch Linux

Arch Linux does not ship Biopython in the official repositories, so install `python-biopython` from
the AUR first (for example with `yay` or `paru`), together with one supported Qt binding from the
official repositories (`python-pyqt6`, `pyside6`, or `python-pyqt5`):

```bash
yay -S python-biopython
sudo pacman -S python-pyqt6        # or pyside6 / python-pyqt5
sudo pacman -U ./fragalyseqt-0.5.4-1-any.pkg.tar.zst
```

All Qt bindings are listed as optional dependencies (`optdepends`) in the package so you can choose
your preferred Qt backend without forcing a specific one. One Qt binding must be installed to run
the GUI.

You can also build the package locally from `packaging/PKGBUILD` using `makepkg -si`.

### Installing from source (Linux / macOS / Windows)

FragalyseQt requires **Python 3.8+** and one supported Qt binding (`PyQt6`, `PyQt5`, or
`PySide6`). Because `pyqtgraph` does not pull in a Qt binding automatically, select one using the
matching extra (`pyqt6`, `pyqt5`, or `pyside6`).

Using a virtual environment with `pip`:

```bash
git clone https://github.com/Dorif/fragalyseqt && cd fragalyseqt
python3 -m venv .venv
source .venv/bin/activate      # On Windows: .venv\Scripts\activate
python -m pip install ".[pyqt6]"
fragalyseqt
```

Using [uv](https://docs.astral.sh/uv/) (standard PEP 517 project):

```bash
git clone https://github.com/Dorif/fragalyseqt && cd fragalyseqt
uv pip install ".[pyqt6]"      # or .[pyside6] / .[pyqt5]
uv run fragalyseqt
```

To install as a standalone tool with `uv`:

```bash
uv tool install ".[pyqt6]"
```

If you prefer installing directly into a system Python where OS packages already provide the Qt
binding and dependencies (and encounter PEP 668 `externally-managed-environment`), you may pass
`--break-system-packages` to `pip3 install .`.

### FreeBSD, OpenBSD, NetBSD, and legacy RHEL/CentOS 7

#### FreeBSD

Install Git, Python 3.8+, pip, and available native dependencies (adjust the `py3XX` prefix to
match your installed Python version, e.g. `py311`), then install FragalyseQt with a Qt binding:

```bash
pkg install git graphics/py-pyqtgraph biology/py-biopython textproc/py-charset-normalizer py311-pip
git clone https://github.com/Dorif/fragalyseqt && cd fragalyseqt
pip-3.11 install ".[pyqt5]" && fragalyseqt
```

Or install all Python dependencies via pip into a virtual environment after installing `git` and
`py311-pip` (make sure the same libraries are not mixed with native packages).

#### OpenBSD

```bash
pkg_add git py3-pip py3-qt5 py3-pyqtgraph py3-biopython py3-charset-normalizer py3-scipy
git clone https://github.com/Dorif/fragalyseqt && cd fragalyseqt && pip3 install . && fragalyseqt
```

(Any pure-Python dependency not provided by ports, such as `platformdirs`, is fetched by pip.)

#### NetBSD

Install native libraries and install `pyqtgraph` via pip (the native NetBSD `pyqtgraph` package
has known issues; adjust `py311` / `pip3.11` to match your Python version):

```bash
pkg_add git py311-pip py311-qt5 py311-biopython py311-charset-normalizer py311-scipy && pip3.11 install pyqtgraph
git clone https://github.com/Dorif/fragalyseqt && cd fragalyseqt && pip3.11 install . && fragalyseqt
```

#### Legacy RHEL / CentOS / Alma / Rocky / Oracle / Scientific 7

These EOL systems do not ship PyQt5 or Python 3.8+ in their base repositories. Install a Python
3.8+ toolchain (e.g. via SCL or source), upgrade pip (`python3 -m pip install --upgrade pip`),
and install FragalyseQt inside a virtual environment with `pip install ".[pyqt5]"`.

### Non-x86 hardware

FragalyseQt is cross-platform across both operating systems and CPU architectures; it has been
run on ARM and RISC-V machines as well as x86_64.

### Known unsupported systems

- **OpenVMS**: No Qt and no stable Python on x86_64.
- **Solaris / Illumos**: SciPy cannot be built/installed reliably.
- **Haiku**: Native `pyqtgraph` package has issues (installable via pip), and the native SciPy
  package is built without `ndimage` while pip builds fail.

## Selecting a size standard

It may feel counterintuitive, but sometimes you must choose a size standard other than the dye
name detected and displayed above the plot.

If a channel-5 ladder (LIZ, CC5, WEN, BTO, etc.) is shown above the plot, but channel 5 contains
no data, select a channel-4 ladder (ROX, CXR, etc.) matching your reagent kit and instrument —
for example, sample files for Profiler Plus, CoFiler, and PowerPlex 16.

## Selecting a sizing algorithm

- **Linear Spline**: Fastest and lightest on resources with moderate precision — suitable for
  very low-power hardware (older netbooks or small SBCs).
- **Cubic Spline** and **Local Southern**: Best general-purpose balance of speed and accuracy.
- **5th-degree Spline**: Slightly higher local precision than Cubic Spline.
  Note that Cubic and 5th-degree splines can suffer from Runge's phenomenon, making them
  unreliable for very small or very large fragment sizes.
- **LSQ-weighted Spline (1st–5th order)**: Provides smoother sizing uniformity; both precision
  and CPU cost increase with polynomial order.
- **Pure LSQ**: Well suited for highly multiplexed, noisy runs with moderate anomalous migration.

Click **SizeCall** after opening a file to size peaks (selecting a panel also triggers sizing
automatically).

## Split-channel view and allele labels

Toggle **Split channels** on the control panel to switch between the default overlay display (all
dye channels on one plot) and a single-channel view:

- Only one dye channel is shown at a time; its dye name appears in the plot title.
- Scroll the mouse wheel over the plot or drag the scrollbar on the right to cycle through
  channels.
- The toggle state is synchronised across all open tabs.

Toggle **Show alleles** on the control panel to show or hide 45° peak annotations (allele calls
or ILS ladder sizes) anchored at each peak tip. Its state is remembered independently for combined
overlay view (off by default to keep dense overlays readable) and split-channel view (on by
default).

## Batch processing

When multiple files from the same run or reagent kit are open, configure peak detection
parameters, baseline correction, size standard, sizing method, panel,
**Min. allele height**, **Min. homozygote height**, **Settings profile**, and channel visibility
on one tab, then click
**Process whole batch** at the bottom of the control panel. All other editable tabs are updated
with the same settings (including sizing, even when no panel is selected) and reanalysed
immediately. Any per-tab sizing failures are collected and reported once at the end rather than
aborting the batch.

## Exporting all open files at once

Use **File → Export whole session** (`Ctrl+Shift+E`) to export CSV peak tables for all open tabs
into a chosen folder. FragalyseQt writes one `.csv` file per tab named after the source
FSA/HID/FRF file (e.g. `sample.fsa` → `sample.csv`). If two open files share the same base name,
a numeric suffix is appended (`sample.csv`, `sample_2.csv`, …) to prevent overwriting.

### Interpreting the `SPU` column (Peak Table, CSV, Database, SOAP)

Every peak table, exported CSV, saved session database record (`peak_call.spu`), and SOAP
`PeakRecord.spu` uses the same binary `SPU` (`0`/`1`) model:

- **`SPU = 0`**: No spectral pull-up/pull-down detected, or unconfirmed (`none` / `uncertain`).
  `Peak Height` and `Peak Area` hold the raw measured values.
- **`SPU = 1`**: Confirmed spectral pull-up or pull-down. This value intentionally combines two
  cases with different `Peak Height`/`Peak Area` and `Allele` semantics:
  - **Suppressed pure pull-up** (or a partial pull-up whose corrected height drops below the
    analytical threshold): `Allele` is left blank (`""`), while `Peak Height` and `Peak Area` retain
    the **raw measured** signal so the physical peak remains visible for review (the peak is
    excluded from genotype calls, stutter parentage, CODIS/DDEM export, and profile comparison).
  - **Corrected partial pull-up / pull-down** (remaining above the analytical threshold):
    `Peak Height` and `Peak Area` already contain the **pull-up-corrected** values (with Gaussian
    area recomputed from the corrected height), and `Allele` is populated when a panel is loaded
    and the peak falls within a locus (if the peak is outside panel loci or no panel is selected,
    `Allele` is blank).

When parsing an exported CSV (or database / SOAP `PeakRecord` rows) from a panel-called run,
`SPU = 1` peaks inside panel loci are straightforward to distinguish by the `Allele` column:
non-empty `Allele` indicates a height/area-corrected partial pull-up, whereas blank `Allele`
indicates a suppressed pure artifact with raw measured height/area (keeping in mind that
off-locus peaks or runs without a panel also have a blank `Allele`).

## FragalyseQt hotkeys

`Ctrl+O` — open file for analysis.

`Ctrl+W` — close current tab.

`Ctrl+Shift+S` — save current session (all open tabs) to database.

`Ctrl+Shift+O` — open a previously saved session from database.

`Ctrl+E` — export analysis results in CSV.

`Ctrl+Shift+E` — export all open tabs to CSV files in a chosen folder.

`Ctrl+I` — export internal analysis in CSV (ABI 3500 and SeqStudio series only).

`Ctrl+Shift+C` — export to CODIS CMF / DDEM XML.

`Ctrl+Shift+M` — compare STR profiles (identity / kinship).

`Ctrl+Shift+R` — save current profile to database.

`Ctrl+Shift+F` — search profile in database.

`Ctrl+Shift+P` — import panel definition to library.

`Ctrl+Shift+A` — add custom size standard.

`F1` — About.

## Saving and restoring sessions

**File → Save Session** (`Ctrl+Shift+S`) saves the complete state of all open tabs — peak
detection parameters, sizing method, panel selection, and all detected peaks with allele calls —
into the local SQLite casework database (`~/.local/share/fragalyseqt/casework.db` on Linux, or
the platform-standard user data directory on macOS and Windows).

**File → Open Session** (`Ctrl+Shift+O`) lists saved sessions and restores them. Before opening,
FragalyseQt verifies every source file against four stored cryptographic hashes (MD5, SHA-1,
SHA-256, and SHA-3/256):

- If all files are intact, the session opens normally and analysis is re-run with the stored
  parameters.
- If any file is missing or modified, a verification dialog explains what changed and offers to
  open in **read-only mode** — the stored peak table and allele calls remain available for
  viewing and export even without the original files.

Sessions are identified by name; saving under an existing name supersedes the previous version
while retaining the full history in the database.

## Allele frequency and mutation rate tables

Population frequency and mutation rate tables are managed through **Settings → Frequency Tables**
(with separate **Frequency Tables** and **Mutation Rates** tabs).

FragalyseQt ships with bundled reference datasets compiled from public forensic literature:
- **Allele frequencies**: 10 pre-installed tables covering NIST 1036 (African American, Asian,
  Caucasian, Hispanic, Combined) and STRidER 2025 (Africa, America, Asia, Europe, Combined).
- **Mutation rates**: Bundled autosomal STR mutation rate table (`AABB_2025_Literature_Autosomal_STR.json`).

Additional **allele frequency tables** can be imported from:
- **CSV / TSV** files with `marker`, `allele`, and `frequency` columns.
- **Familias `.fam`** files.
- **GeneMarker / GeneMarkerHID `.txt`** files — tab-delimited files with a `POPULATION` /
  `PANELNAME` / `VERSION` header followed by `MARKER` blocks (population and panel names are
  extracted automatically; `N<tab><count>` sample-count lines are handled).
- **STRidER XML / CSV** files (offline import or online update from STRidER).

Additional **mutation rate tables** can be imported offline from local CSV/TSV, Familias `.fam`,
XML, or JSON files.

User tables are stored as JSON files in `~/.local/share/fragalyseqt/freqtables/` and
`~/.local/share/fragalyseqt/mutationrates/` (on Linux) and are immediately available for forensic
statistics calculations.

Full scientific and technical citations for the sizing algorithms, statistical models, bundled
population datasets, and format specifications are listed in [REFERENCES.md](REFERENCES.md).

## Reference profiles and forensic comparison

Reference profiles (known-donor STR genotypes) are stored in two separate SQLite databases
created automatically at first launch inside the user data directory:

- **Casework** (`casework.db`) — analytical sessions and profiles associated with case files.
- **Reference profiles** (`refprofiles.db`) — a standalone reference library independent of any
  particular case.

Key workflows:
- **Analysis → Save Profile to Database** (`Ctrl+Shift+R`): Prompts you to choose the target
  database explicitly (**Casework** or **Reference profiles**) — no default is assumed, in
  keeping with forensic chain-of-custody requirements.
- **Analysis → Search in Database** (`Ctrl+Shift+F`): Searches an open tab or a stored profile
  against both databases.
- **Analysis → Compare Profiles** (`Ctrl+Shift+M`): Performs single-source identity (RMP / LR)
  and kinship (H1 vs H2) calculations with optional θ (F_ST) and mutation rate
  modelling, and exports results to CSV or PDF.
- **Settings → Reference Profiles**: Manage stored profiles across both databases and import
  profiles from CODIS XML files.

## Obtaining panel definitions, size standards, and population data

FragalyseQt does not redistribute proprietary third-party panel definitions, bin sets, or commercial population databases. Instead, it supports importing common open and interoperable file formats — including NCBI OSIRIS XML, GeneMapper-compatible tab-delimited panel/bin/stutter files, GeneMarker-compatible XML panels, CSV/TSV, Familias `.fam`, and STRidER XML/CSV — so laboratories can work with files they have independently obtained or created.

### Public and open-access resources

- **Panel definitions**: Public-domain NCBI OSIRIS kit definitions (`<KitData>` XML) are available from the [NCBI OSIRIS](https://www.ncbi.nlm.nih.gov/osiris/) project and its [GitHub repository](https://github.com/ncbi/osiris).
- **Allele frequency and mutation rate tables**: FragalyseQt includes bundled tables compiled from publicly available forensic datasets and peer-reviewed literature (such as NIST, STRidER, and AABB). Additional or updated allele frequency tables can be obtained from public repositories such as [STRidER](https://strider.online/) and imported locally via **Settings → Frequency Tables**.

### Reagent kit manufacturer resources

Kit manufacturers generally publish panel, bin, and stutter definition files for their kits on their official technical-resource portals (registration or acceptance of vendor terms may be required):

- **Thermo Fisher Scientific / Applied Biosystems** — official technical-resources and software download pages on `thermofisher.com`, such as the [GeneMapper ID-X](https://www.thermofisher.com/us/en/home/technical-resources/software-downloads/genemapper-id-x-software.html) and [GeneMapper ID](https://www.thermofisher.com/us/en/home/technical-resources/software-downloads/genemapper-id-software.html) pages, or the respective kit product pages.
- **Promega** — [Software & Firmware Resources](https://worldwide.promega.com/resources/software-firmware/) for Promega STR and MSI kits (registration/email may be required by the vendor).
- **QIAGEN** — the "Software-related downloads" or technical-resources section of the corresponding kit product pages on `qiagen.com`.

### Using your laboratory's own or exported files

If your laboratory maintains custom panel definitions, size standards, or allele frequency tables — or exports its own definitions in compatible formats (GeneMapper-compatible tab-delimited text, GeneMarker-compatible XML, CSV/TSV, or Familias `.fam`) — you can import those files directly into FragalyseQt.

If you intend to use any vendor-supplied files obtained with third-party software, review the applicable End-User License Agreement (EULA) and vendor terms first to verify that such use is permitted.

*Notice: All third-party company names, product names, and trademarks mentioned in this documentation (including Thermo Fisher Scientific, Applied Biosystems, GeneMapper, GeneMapper ID-X, GlobalFiler, SeqStudio, RapidHIT, Promega, PowerPlex, QIAGEN, Investigator, SoftGenetics, GeneMarker, and GeneMarkerHID) are the property of their respective owners and are referenced solely to describe file-format interoperability and instrument compatibility. FragalyseQt is an independent open-source project and is not affiliated with, endorsed by, or sponsored by any of these organizations. Users are solely responsible for ensuring that their acquisition and use of any third-party panel definitions, size standards, or population datasets comply with the respective provider's license terms and applicable laws.*

## SOAP API

FragalyseQt includes a built-in SOAP 1.1 server for integration with LIMS and laboratory web
tools. Enable it in **Settings → SOAP API** and configure the bind address (default `127.0.0.1`),
port (default `8742`), and optional API token.

Once enabled, the service is available at `http://127.0.0.1:8742/FragalyseQtService` with the
WSDL at `?wsdl`. The 34 WSDL operations cover reading peak tables and raw signals, submitting
files, triggering single-tab reanalysis and batch processing, managing saved analysis settings
profiles, saving/restoring sessions, managing panels and frequency tables, reference profile CRUD
and search, identity/kinship comparisons with PDF report generation, and CSV / DDEM XML export.

The `StoreRefProfile` and `ImportRefProfile` operations both require a mandatory `database`
parameter (`"casework"` or `"refprofiles"`). The destination must be stated explicitly — no
default is implied.

A test client script is provided in `contrib/soap_test_client.py` (requires `python3-zeep`).

## Roadmap

Planned future work includes:
- PostgreSQL and ImmuDB database backends for multi-user and chain-of-custody forensic workflows.
- Mixture deconvolution and multi-contributor interpretation tools.
- Continued improvements to allele binning and additional CE file format support.

## About test files origin

FSA files from ABI 3100 and HID files from ABI 3500 are from the NCBI OSIRIS test file set. NCBI
OSIRIS is public domain software:
- Source: https://github.com/ncbi/osiris
- Home page: https://www.ncbi.nlm.nih.gov/osiris/

Files from ABI 310 are from the MLPAinter project, licensed under GNU GPL v3:
- Source code: https://code.google.com/archive/p/mlpainter/
- Publication: https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-11-67

NIST STR files are from the NIST Forensic DNA Open Dataset v. 1.3.0
(https://data.nist.gov/od/id/mds2-2157/pdr:v/1.3.0) and NIST mixtures STR files are from v. 1.4.1
(https://data.nist.gov/od/id/mds2-2157/pdr:v/1.4.1). A copyright notice is included in the
corresponding directory in accordance with the NIST Fair Use policy
(https://www.nist.gov/open/copyright-fair-use-and-licensing-statements-srd-data-software-and-technical-series-publications).
Panel files shipped within those datasets are placed in a separate directory to avoid duplication.

SeqStudio GlobalFiler and RapidHIT ID v1.x files were obtained by the author and contain no
personal data of other individuals.

COrDis Plus files for Nanophore-05 and SeqStudio were provided by Dmitrii Romaniuk (ISB, Moscow)
and contain no personal data.

Superyears Honor 1616 files were provided by Vadim Ponkratov ("Litolab", Berdsk, Russia) and
contain no personal data.

## Support

You can help by providing sample run files from CE instruments not yet tested with FragalyseQt,
contributing patches, or supporting development financially. Contact the author via email
(`dorif11 AT gmail DOT com`), Telegram (`t.me/nurgle`), or GitHub.

## License

- **GNU GPL v3** for versions prior to 0.4.x.
- **GNU AGPL v3** for versions 0.4 and later.
