HOSTED EDITION: follow DEPLOY.txt for networking and hosting; older local-only statements below are historical.

SPECTRALAB — MASSBANK EXPLORER (RESEARCH PROTOTYPE)

QUICK START
Open index.html in Chrome, Firefox or Edge. Load API example, review the list,
check the acknowledgement, and click Search MassBank Europe. Internet needed.
If the browser blocks the API (CORS) or direct file access, use the local server:
  1. Unzip this folder.
  2. Open Terminal in the extracted folder (cd /path/to/massbank_site).
  3. Run python3 server.py (Windows: py server.py).
  4. Open http://127.0.0.1:8765/ if not automatically opened.
Python 3.9+; no third-party packages. Ctrl+C stops it. Server binds loopback only.
No images or raw files are uploaded. Reviewed peak lists and selected filters
are sent to the public MassBank service via GET; do not submit confidential
spectra without appropriate authorization. The browser may retain downloads.

IMAGE WORKFLOW
Upload an upright single linear stick plot. Enter left/right m/z and the top
intensity; click the bottom-left baseline and top-right corner at those values.
Choose peak color and click Detect sticks, or Pick peak tips manually.
Review/edit extracted peaks and settings. Image measurements are approximate;
manual labels or instrument exports are preferable for accurate m/z values.

OFFLINE WORKFLOW
Download individual authentic MassBank .txt records from the data repository
https://github.com/MassBank/MassBank-data or the MassBank website. Import them
in Search settings. Use Search imported reference records. Offline results
are restricted to these files, and use local cosine, not the MassBank engine.
Supports two-column peak lists, CSV, TSV and a single MGF block. Does not
support vendor raw, mzML, PDF, multiple spectra, logarithmic plots, profile
spectra, chromatograms or automated text-label OCR.

VALIDATION STATUS
Prototype only; no independent scientific validation or measured accuracy.
MassBank API is based on the documented /records/search and /records/{accession}
contracts. Network access from the build environment was unavailable, so live
end-to-end API operation and browser CORS could not be confirmed. The local
server is supplied as a CORS fallback, not a guarantee of service uptime.
Scores rank spectra and are not probabilities. Verify conditions, precursor,
ionization, adduct, collision energy, retention time and authentic standard.
Local comparison uses greedy one-to-one peak matching by intensity product
within a user-selected absolute Da tolerance. No false discovery rate or
structural prediction is implemented. No forced identity; no invented results.

SOURCES
https://massbank.eu/MassBank-api/ui/
https://github.com/MassBank/MassBank3
https://doi.org/10.1093/nar/gkaf1193
MassBank Europe and record contributors; record-specific licenses apply.

VERSION 2 — GRAY RESEARCH WORKSPACE
Uncertainty: after a search, use Test ranking stability. Uniform independent
perturbations of m/z and relative intensity are applied with a seeded random
number generator. The comparison uses local cosine for at most 12 loaded
candidate records, not a fresh MassBank query. Ties are recorded separately.
Rank frequency is not confidence, probability, or a validated uncertainty.
Fragmentation: enter a precursor and charge, select a product peak (or click
on the plot), and screen against the built-in common neutral losses. Use the
illustrative acetaminophen example for a quick demonstration. Optional
structure mapping: install RDKit with python3 -m pip install rdkit, run
python3 server.py, and open the localhost page. The endpoint depicts a neutral
SMILES and highlights non-ring single bonds whose hydrogen-capped cleavage
fragment has a matching mass. It does not predict rearrangements, ion chemistry,
mechanism or all possible fragments. A matching loss may have no highlighted
bond; for example a ketene elimination can involve rearrangement.
Transformations: provide comparable parent and observed precursor ions with
same charge/adduct; scan known mass changes. Do not use MS/MS products as
metabolite precursors. Example inputs are explicitly simulated.
Combined report exports JSON with selected comparison, stability, fragmentation,
transformation findings and evidence-specific next-experiment suggestions.
All additional modules are local; only explicit library queries use internet.
The software has not been scientifically validated; live MassBank access has
not been verified from the build environment.
