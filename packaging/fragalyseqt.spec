Name:           fragalyseqt
Version:        0.5.4
Release:        1%{?dist}
Summary:        DNA fragment analysis tool
License:        AGPL-3.0-or-later
URL:            https://github.com/Dorif/fragalyseqt
Source0:        %{name}-%{version}.tar.gz

%define _buildhost reproducible
%define _buildtime 1797465600

# Two builds are produced, deliberately: one on Fedora that installs on every
# RPM distribution (openSUSE included), and one on ALT Linux, whose package
# naming and dependency generators differ irreconcilably.
#
# Distribution-specific macros (%%_docdir, %%_licensedir, %%__python3, ...) are
# NOT used anywhere in this spec on purpose: they resolve to different paths on
# different distributions, which would make the build non-reproducible and the
# resulting package non-portable. Paths are hardcoded instead.
%if "%{_vendor}" == "alt"
%global is_alt 1
%else
%global is_alt 0
%endif

BuildArch:      noarch
Group:          Sciences/Biology
BuildRequires:  python3
%if 0%{is_alt}
# ALT's rpm-build hard-depends on rpm-macros-python (Python 2 era), which
# registers a /usr/lib/rpm/python.prov generator whose python.prov.py helper
# is not shipped. Any package containing .py files therefore fails at
# "Finding Provides". The generators are switched off here; every dependency
# of this package is declared explicitly below anyway. Scoped to ALT so the
# universal RPM keeps its automatic detection.
AutoReq:        no
AutoProv:       no
Requires:       python3 >= 3.8
Requires:       python3-module-pyqtgraph >= 0.11.0
# ALT splits numpy.testing into a separate package, and the application does
# not work correctly without it. It hard-depends on python3-module-numpy of
# the same version, so numpy itself is pulled in by this line.
Requires:       python3-module-numpy-testing
Requires:       python3-module-scipy >= 1.5.0
Requires:       python3-module-charset-normalizer
Requires:       python3-module-platformdirs >= 2.0
Requires:       python3-module-PyQt5
# ALT splits parts of the Python standard library into separate packages.
Requires:       python3-modules-sqlite3
# ALT has no Biopython package; it is installed from PyPI in %%post, which
# keeps this package noarch instead of one build per architecture.
Requires:       python3-module-pip
# Needed only if PyPI has no matching Biopython wheel and pip has to build it.
Requires:       gcc
Requires:       python3-dev
%else
# Portable dependencies: one Fedora-built package must resolve on Fedora, RHEL
# and openSUSE alike, so every name is an alternation of the spellings used by
# those distributions. On openSUSE the versioned python313-* packages provide
# the unversioned python3-* names, so the python3-* spelling resolves there.
Requires:       python3 >= 3.8
Requires:       (python3-pyqtgraph >= 0.11.0 or python-pyqtgraph >= 0.11.0)
Requires:       (python3-biopython >= 1.58 or python-biopython >= 1.58)
Requires:       (python3-numpy or python-numpy)
Requires:       (python3-scipy >= 1.5.0 or python-scipy >= 1.5.0)
Requires:       (python3-charset-normalizer or python-charset-normalizer)
Requires:       (python3-platformdirs >= 2.0 or python-platformdirs >= 2.0)
Requires:       (python3-qt5 or python3-pyqt5 or python3-PyQt5 or python3-qt6 or python3-pyside6)
Recommends:     (python3-zeep or python-zeep)
%endif

%description
CE-machine-independent tool for fragment analysis data processing.
Supports baseline correction and denoising, selective channel hiding,
sub-datapoint peak detection with saturated-peak recovery, automatic
cross-channel pull-up/pull-down filtering, fragment sizing, allele
binning using GeneMapper, GeneMarker and NCBI OSIRIS panels, multi-
window stutter filtering, CSV export, CODIS CMF export and import
(3.2, 3.3 and Rapid Import), and DDEM 0.9 XML export. It also provides
a reference-profile database with profile comparison and search,
forensic STR statistics (identity LR, flexible H1 vs H2 kinship,
theta and mutation modelling) with allele frequency and mutation rate
tables, reusable analysis profiles, and a SOAP API.

%prep
%setup -q

%build

%install
install -dm755 %{buildroot}/usr/lib/fragalyseqt
cp -a src/fragalyseqt/. %{buildroot}/usr/lib/fragalyseqt/
find %{buildroot}/usr/lib/fragalyseqt -type d -name '__pycache__' -prune -exec rm -rf {} +
find %{buildroot}/usr/lib/fragalyseqt -type f -name '*.pyc' -delete
python3 -m compileall -d /usr/lib/fragalyseqt -q %{buildroot}/usr/lib/fragalyseqt
python3 -O -m compileall -d /usr/lib/fragalyseqt -q %{buildroot}/usr/lib/fragalyseqt

install -dm755 %{buildroot}/usr/bin
cat > %{buildroot}/usr/bin/fragalyseqt << EOF
#!/usr/bin/python3
import sys
sys.path.insert(0, '/usr/lib')
from fragalyseqt.main import main
main()
EOF
chmod 755 %{buildroot}/usr/bin/fragalyseqt

install -Dm644 packaging/fragalyseqt.desktop \
    %{buildroot}/usr/share/applications/fragalyseqt.desktop
install -Dm644 packaging/fragalyseqt.png \
    %{buildroot}/usr/share/icons/hicolor/512x512/apps/fragalyseqt.png
install -Dm644 README.md \
    %{buildroot}/usr/share/doc/fragalyseqt/README.md
install -Dm644 COPYING \
    %{buildroot}/usr/share/licenses/fragalyseqt/COPYING

%post
%if 0%{is_alt}
# ALT Linux does not package Biopython. Installing it here keeps this
# package architecture-independent instead of shipping one build per
# architecture with Biopython's compiled extensions bundled in.
if ! python3 -c 'import Bio' >/dev/null 2>&1; then
    python3 -m pip install --quiet biopython 2>/dev/null || true
    if ! python3 -c 'import Bio' >/dev/null 2>&1; then
        echo "WARNING: fragalyseqt could not install Biopython from PyPI." >&2
        echo "         The application will not start until it is available." >&2
        echo "         Install it manually: python3 -m pip install biopython" >&2
    fi
fi
%endif

%files
/usr/lib/fragalyseqt/
/usr/bin/fragalyseqt
/usr/share/doc/fragalyseqt/README.md
/usr/share/licenses/fragalyseqt/COPYING
/usr/share/applications/fragalyseqt.desktop
/usr/share/icons/hicolor/512x512/apps/fragalyseqt.png

%changelog
* Thu Dec 17 2026 Alexandr Dorif <dorif11@gmail.com> - 0.5.4-1
- Forensic STR statistics: identity LR, flexible kinship hypothesis testing
  (arbitrary H1 vs H2 pairs, Fung & Hu 2008), expanded theta (F_ST)
  correction with an empirical/small-population estimator, and stepwise
  mutation modelling (SMM) with bundled AABB 2025 literature mutation rates
  and offline import (JSON, CSV/TSV, Familias .fam, STRidER XML).
- Allele frequency tables: NIST 1036 and STRidER 2025 bundled out of the box
  (STRidER 2025 Combined default), plus Familias .fam, GeneMarker, CSV/TSV
  and STRidER import.
- Reference profile database with append-only storage, search, comparison
  dialog with CODIS XML import, and PDF/CSV report export.
- CODIS CMF export and import extended to standard 3.3 and Rapid Import CMF
  (3.2 retained) with format auto-detection; DDEM 0.9 DNA data exchange XML
  export added (GUI and SOAP API).
- Analysis parameter profiles (save, load, apply across tabs/batch and via
  SOAP API) and toggleable allele labels in both combined and split views.
- SOAP API extended to 34 operations with updated WSDL; frequency table,
  mutation rate and reference profile manager dialogs; GeneMapper XML size
  standard import with instant list refresh.
- Smarter ILS ladder alignment (relative-spacing consensus matcher, sub-
  ladders and missing early peaks) and log-parabolic sub-datapoint peak
  refinement with saturated-peak flank recovery.
- Promega J6 dye set support: parse the ABIF DySN1 tag in .hid files and
  swap displayed channel 5/6 dye labels and wavelengths so they match the
  actual channel order in Promega J6 runs (e.g. PowerPlex Fusion 6C).
- Simplified Chinese localisation (experimental; 8 UI languages total) with
  full localisation key parity.
- Added scientific and technical bibliography (REFERENCES.md, including
  signal-processing, baseline correction, ILS alignment and pull-up
  citations), updated README and localized About dialog across all 8 UI
  languages, and fixed error-path handling when importing panels into the
  library.
- Panel import and stutter filtering overhaul: support multiple minus/plus
  bp-window stutter rules per locus (GeneMapper ID-X and GeneMarker HID,
  e.g. PowerPlex Fusion 6C -4/-2 bp stutters), allow locus off-ladder
  (MARKER:OL) peaks to act as stutter-filter parents, fix GeneMarker XML
  DecimalStutterPer scaling and virtual-allele (Control='0') detection,
  skip disabled loci, guard companion file merges, display virtual alleles
  without '*' suffixes (retaining the virtual flag in panel definitions),
  and skip OL/? labels (cleaning legacy '*' suffixes) in CODIS/DDEM export
  and profile comparison.
- Model-based cross-channel pull-up / pull-down filtering (Goor et al. 2021
  LMS + quadratic regression with always-on two-stage LoG/Ricker
  morphological shape guard): runs automatically on multi-channel runs,
  suppresses pure pull-up artifacts, restores partial and pull-down heights
  before stutter/threshold calls, and integrates with peak tables, CSV/CODIS/
  DDEM export and profile comparison; stored analysis profiles gracefully
  ignore retired parameter keys.
- Fixed tab, plot widget and allele label memory leaks when closing or
  re-rendering tabs.
- Security and thread-safety hardening: DTD/XXE-safe XML parsing (safexml),
  URL/path validation on table imports, HTML-escaped PDF output, 0600 SOAP
  settings permissions, thread-safe SQLite/SOAP/Qt marshalling, atomic JSON
  writes, and modular decomposition of core modules.
* Tue May 19 2026 Alexandr Dorif <dorif11@gmail.com> - 0.5.3-1
- Smart ILS ladder alignment via relative spacing pattern matching.
- Performance optimisations and code quality improvements.
- Bug fixes: session restore, read-only tab rendering, stutter filter.
- UI improvements for HID users.
* Fri May 08 2026 Alexandr Dorif <dorif11@gmail.com> - 0.5.2-1
- Batch processing, session CSV export, SOAP API, database design.
* Wed May 06 2026 Alexandr Dorif <dorif11@gmail.com> - 0.5.1-2
- Ensuring compatibility with SUSE and AltLinux based distros, moving towards reproducible builds.
* Wed Apr 29 2026 Alexandr Dorif <dorif11@gmail.com> - 0.5.1-1
- Initial RPM packaging
