# Numerical environments

The four explicit Conda specifications identify the packages and builds used on Linux x86-64. Run these commands from the prepared `analysis_source` directory. An absolute path outside the repository can be used for the environment root.

```bash
for name in bulk2 protein scrna ST_rna; do
  conda create --yes --prefix "$PWD/.envs/$name" --file "envs/$name-linux-64.lock"
done
```

Install the spatial Python dependencies and verify the nuclear R overlays in their own library.

```bash
E="$PWD/.envs"
"$E/ST_rna/bin/python" -m pip install -r envs/spatial-python-requirements.txt
mkdir -p "$E/nuclear-library"
"$E/scrna/bin/Rscript" nuclei/runtime.R install "$E/nuclear-library"
"$E/scrna/bin/Rscript" nuclei/runtime.R check "$E/nuclear-library"
```

The protein Python distribution runs the numerical fits and the bulk2 R library supplies limma and edgeR. Pass the bulk2 R executable with `--rscript "$PWD/.envs/bulk2/bin/Rscript"` when running RNA models. Nuclear and spatial work uses the separate scrna and ST_rna environments. The nuclear scripts describe additional R packages outside the Conda snapshot. The protein dropout model requires proDA 1.20.0 and extraDistr 1.10.0.5. Install the SHA-256-verified historical source builds into a private library. The helper requires the R build toolchain and package dependencies in the protein/bulk2 specifications. The validation run compiled both source packages into a new library and checked their reported versions.

```bash
R_LIBS_USER="$PWD/.envs/bulk2/lib/R/library" python envs/install_proda.py \
  --r "$PWD/.envs/protein/bin/R" --library "$PWD/.envs/proda-library"
```

Use `--protein-r-library "$PWD/.envs/proda-library"` with the top-level protein stage to select the new library. Supply an optional `--source-cache PATH` if the two public source tarballs are already available. The GSE208639 annotation verifier uses org.Hs.eg.db 3.20.0 in scrna. Run it in a process with the scrna R library available. The numerical jobs reproduced on the validation server used existing version-pinned Conda installations. The explicit specifications record the builds for new installations. The two extra R packages were built separately in that validation run.


## Analysis Python packages

The numerical RNA, regulatory and protein stages used the protein interpreter with NumPy 2.5.4, pandas 3.0.6 and SciPy 1.18.1 from the explicit Conda file. The scrna installation used NumPy 2.2.6, pandas 2.3.3 and SciPy 1.15.2 from Conda. Its h5py 3.16.0 was installed by pip. The spatial stage used scanpy 1.11.5, anndata 0.12.19 and h5py 3.16.0 supplied by ST_rna Conda. To recreate the additional scrna package in the pinned environment, run the following command.

```bash
"$PWD/.envs/scrna/bin/python" -m pip install --no-deps h5py==3.16.0
```
