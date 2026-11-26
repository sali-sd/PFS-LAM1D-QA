# PFS LAM1D QA

Quality-assurance tool for PFS/Subaru LAM1D (1D redshift pipeline) outputs.
For one LAM1D run it reads the per-object FITS files and runs two QAs in a single pass:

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
   - Streams the RV catalog in chunks and cross-matches it with the LAM1D objects.
   - Keeps stars with catalog RV error `≤ cat_rv_err_max` and LAM1D class `STAR`.
   - Computes the velocity match rate (`|Δv| ≤ v_limit`), median Δv and NMAD.
   - Writes a QA PDF: LAM1D vs catalog radial velocity, and Δv vs r-band magnitude.

Summary statistics are printed to the terminal (or log file) as the script runs.

## Outputs

All outputs are written to `--qa_output_dir` (default: the current directory) and named
`{run_tag}_{objects}_{content}`, where `run_tag = {run_name}_{rerun}_{lam1d_output_dir}`.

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
| `--lam1d_dir` | Root directory for LAM1D outputs |
| `--run_name` | Run name (e.g. `S25`, `run29`) |
| `--rerun` | Rerun date tag |
| `--lam1d_output_dir` | LAM1D output directory name, read from `{lam1d_dir}/{run_name}/{rerun}/{lam1d_output_dir}` |
| `--drp2d_dir` | Butler repository for the corresponding 2D DRP data |
| `--qa_output_dir` | Directory where all QA outputs are saved (created if missing) |

Example:

```bash
python 1dQA.py \
    --lam1d_dir /lfs_pfs/Subaru/PFS/1d/lam1d \
    --run_name run29 \
    --rerun 20260909 \
    --lam1d_output_dir brn_400_960_stellar_output \
    --drp2d_dir /lfs_pfs/Subaru/PFS/data/datastore_20260226 \
    --qa_output_dir /path/to/qa_output
```

To run in the background on a server and keep a log:

```bash
nohup python 1dQA.py --run_name run29 --rerun 20260909 \
    --lam1d_output_dir brn_400_960_stellar_output > 1dQA.log 2>&1 &
```

Progress is written to the log as it happens. `python 1dQA.py --help` lists all options and their defaults.

The catalog paths and QA limits are set in Step 1 at the top of [`1dQA.py`](1dQA.py), and normally
stay the same between runs so that results are comparable:

```python
specz_catalog_path = "/path/to/catalog_specz_master.csv"   # spec-z catalog (GALAXY/QSO)
rv_catalog_path    = "/path/to/catalog_rv_master_v1.csv"   # stellar RV catalog
matching_threshold_arcsec = 1.0   # sky cross-match radius (arcsec)
z_limit_gal = 0.01                # max |Δz| for a GALAXY redshift match
z_limit_qso = 0.02                # max |Δz| for a QSO redshift match
v_limit     = 15.0                # km/s; max |Δv| for a STAR velocity match
cat_rv_err_max = 5.0              # km/s; stars with a larger catalog RV error are left out
```

The script validates the Butler repository and the collection `PFS/science/{run_name}/coadd.{rerun}`
before processing, and exits with a clear error message if they are not accessible.
