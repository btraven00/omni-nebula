# omni-nebula

Omnibenchmark module for the differential expression track of [sc-brrr](https://github.com/btraven00/sc-brrr): [NEBULA](https://github.com/lhe17/nebula) 1.5.9 (He et al. 2021, Commun. Biol. 4:629), model `NBGMM`, method `LN`, donor as random effect. CPU.

## Contract

Input `--data_h5ad`: counts in `X` (cells x genes, CSR), `obs["donor"]`, `obs["treatment"]` (0/1), as
[omni-de-thinning](https://github.com/btraven00/omni-de-thinning) writes it. Also `--output_dir`, `--name`, `--threads` (default 8).

Outputs:

- `{name}_de.tsv`: `gene_id`, `log2fc` (treated against control), `pvalue`, `converged`; one row per gene, in the input's order; a failed fit has `NA`.
- `{name}_de.json`: method, version, threads, `fit_seconds` (model fit and test, without I/O).

Normalisation: each cell's total count. Design: intercept + treatment.

`converged`: NEBULA's convergence code above -20 (1 and -10 are converged; -20 or lower is a possible failure).

## Run

```
micromamba create -p ./env -f envs/nebula.yml
./env/bin/Rscript nebula.R --data_h5ad data.h5ad --output_dir out --name nebula
```
