# PFS LAM1D QA

Quality-assurance tool for PFS/Subaru LAM1D (1D redshift pipeline) outputs.  
For a given observing run it reads the per-object FITS files and runs two QAs in a single pass:

- **Redshift QA (GALAXY / QSO):** cross-matches against a reference spectroscopic-redshift catalog.
- **Stellar velocity QA (STAR):** cross-matches against a reference stellar radial-velocity catalog.

## What it does

For each object the script reads from the LAM1D FITS file
(`{catid}_{obj_group}/data/pfsCoZcandidates-*.fits`):

- **TARGET** — coordinates, object IDs, target type
- **CLASSIFICATION** — best-fit class (`GALAXY`, `QSO`, `STAR`)
- **GALAXY / QSO / STAR CANDIDATES** — redshifts / velocities, probabilities, emission-line fits
(the best candidate per object is selected by `cRank`)

It then:

1. Merges all catid / obj_group directories into a single table and removes sky fibres (`targetType == 2`).
2. **Redshift QA**
   - Cross-matches with the spec-z catalog (sky-coordinate matching).
   - Computes redshift match rates (`|Δz| ≤ z_limit_gal` for galaxies, `|Δz| ≤ z_limit_qso` for QSOs)
    and classification match rates.
   - Writes a QA PDF: class-matched LAM1D vs catalog spec-z, and Δz vs r-band magnitude.
   - Selects representative *unmatched* objects using KMeans clustering and plots their spectra
    (main panel plus four emission-line zooms).
3. **Stellar velocity QA**
   - Cross-matches with the RV catalog (sky-coordinate matching).
   - Keeps stars with catalog RV error `≤ cat_rv_err_max` and LAM1D class `STAR`.
   - Computes the velocity match rate (`|Δv| ≤ v_limit`), median Δv and NMAD.
   - Writes a QA PDF: LAM1D vs catalog radial velocity, and Δv vs r-band magnitude.

Summary statistics are printed to the terminal (or log file) as the script runs.

## Outputs

All outputs are written to `--qa_output_dir` (default: the current directory) and named
`{run_tag}_{objects}_{content}`, where `run_tag` joins the last three folders of `--lam1d_run_dir`
with underscores (`.../run29/20261102/brn_400_960_stellar_output` gives `run29_20261102_brn_400_960_stellar_output`).

| File | Contents |
| --- | --- |
| `{run_tag}_all_lam1d.csv` | All LAM1D objects (sky fibres removed) |
| `{run_tag}_galqso_catalog_matched.csv` | Objects cross-matched with the spec-z catalog |
| `{run_tag}_galqso_redshift_qa.pdf` | Spec-z comparison and Δz vs mag plots (GALAXY and QSO) |
| `{run_tag}_galqso_unmatched_spectra.pdf` | Spectrum + zoom panels for representative unmatched GALAXY/QSO objects |
| `{run_tag}_star_catalog_matched.csv` | Objects cross-matched with the RV catalog (all matches, before the RV error cut) |
| `{run_tag}_star_velocity_qa.pdf` | Radial-velocity comparison and Δv vs mag plots (STAR) |

## Requirements

- The LSST / PFS 2D DRP stack (`lsst.daf.butler`, `pfs.datamodel`)
- `numpy`, `pandas`, `matplotlib`, `astropy`, `scipy`, `scikit-learn`
- A spec-z catalog CSV with at least `ra`, `dec`, `z`, `zerr`, `spectype`, `mag_r`, `mag_err_r`
- An RV catalog CSV with `source`, `id`, `gaia_source_id`, `ra`, `dec`, `rv`, `rv_err`, `rv_std`,
`n_obs`, `n_surveys`, `mag_g`, `mag_r`, `mag_z`, `mag_system`

## Usage

The run-specific inputs are given on the command line. Each has a default, so any option
that is left out uses the value set in the script:

| Option | Description |
| --- | --- |
| `--lam1d_run_dir` | LAM1D output directory, `{lam1d_root}/{run_name}/{rerun}/{output_dir}`, containing the `{catid}_{obj_group}` folders (default: `/lfs_pfs/Subaru/PFS/1d/lam1d/run29/20261102/brn_400_960_stellar_output`) |
| `--drp2d_dir` | Butler repository for the corresponding 2D DRP data (default: `/lfs_pfs/Subaru/PFS/data/datastore_20260226`) |
| `--collections` | Butler collection holding the coadds (default: `PFS/science/run29/coadd.20261102`) |
| `--combination` | `pfsCoadd` combination, e.g. `brn_run29` or `bmn_run29` (default: `brn_run29`) |
| `--qa_output_dir` | Directory where all QA outputs are saved, created if missing (default: `.`, the current directory) |

The 1D side (`--lam1d_run_dir`) and the 2D side (`--drp2d_dir`, `--collections`, `--combination`) are set
independently, so a LAM1D rerun can be paired with any coadd collection. The combination is the third part
of the coadd file names in the datastore, e.g. `brn_run29` in
`pfsCoadd_PFS_brn_run29_1006_1_PFS_science_run29_coadd_20261102_brn_....fits`.

The examples below set every option to its default value (run29, LAM1D rerun 20261102, stellar output),
so they are equivalent to running `python 1dQA.py` with no options. Replace the values for other runs.

Example:

```bash
python 1dQA.py \
    --lam1d_run_dir /lfs_pfs/Subaru/PFS/1d/lam1d/run29/20261102/brn_400_960_stellar_output \
    --drp2d_dir /lfs_pfs/Subaru/PFS/data/datastore_20260226 \
    --collections PFS/science/run29/coadd.20261102 \
    --combination brn_run29 \
    --qa_output_dir .
```

To run in the background on a server and keep a log:

```bash
nohup python 1dQA.py \
    --lam1d_run_dir /lfs_pfs/Subaru/PFS/1d/lam1d/run29/20261102/brn_400_960_stellar_output \
    --drp2d_dir /lfs_pfs/Subaru/PFS/data/datastore_20260226 \
    --collections PFS/science/run29/coadd.20261102 \
    --combination brn_run29 \
    --qa_output_dir . > 1dQA.log 2>&1 &
```

Progress is written to the log as it happens, starting with the directories, collection and combination
being used. `python 1dQA.py --help` lists all options and their defaults.

The catalog paths and QA limits are set in Step 1 at the top of [`1dQA.py`](1dQA.py), and normally
stay the same between runs so that results are comparable:

```python
specz_catalog_path = "/path/to/redshift/catalog"   # spec-z catalog (GALAXY/QSO)
rv_catalog_path    = "/path/to/RV/catalog"   # stellar RV catalog
matching_threshold_arcsec = 1.0   # sky cross-match radius (arcsec)
z_limit_gal = 0.01                # max |Δz| for a GALAXY redshift match
z_limit_qso = 0.02                # max |Δz| for a QSO redshift match
v_limit     = 15.0                # km/s; max |Δv| for a STAR velocity match
cat_rv_err_max = 5.0              # km/s; stars with a larger catalog RV error are left out
```

Before processing, the script checks that the LAM1D directory exists, that the Butler repository and
collection are accessible, and that the collection contains `pfsCoadd` data for the given combination.
It exits within seconds with a clear error message if any of these fail.
