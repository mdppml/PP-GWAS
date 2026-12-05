# 🧬🔒 PP-GWAS: Privacy Preserving Multi-Site Genome-wide Association Studies

Official code for **[PP-GWAS: Privacy Preserving Multi-Site Genome-wide Association Studies](https://doi.org/10.1038/s41467-025-66771-z)**, by Arjhun Swaminathan, Anika Hannemann, Ali Burak Ünal, Nico Pfeifer and Mete Akgün, Nature Communications 16, 11030 (2025). PP-GWAS (Privacy Preserving Multi-Site Genome-wide Association Studies, Nature Communications 2025) runs multi-site GWAS without pooling genotypes, using randomized encoding, at twice the computational speed of comparable methods. It performs stacked ridge regression on a linear mixed model, following the REGENIE approach, for quantitative phenotypes, and it is secure in an all-but-one semi-honest adversary setting with one helper party. This repository holds everything needed to reproduce the paper's experiments: synthetic data generation, data loading, the distributed computation and the reported results.

| | |
|---|---|
| Paper (open access) | https://doi.org/10.1038/s41467-025-66771-z |
| Preprint (arXiv) | https://arxiv.org/abs/2410.08122 |
| Code archive, all versions (Zenodo concept DOI) | https://doi.org/10.5281/zenodo.17580282 |
| Code archive, v1.0 (Zenodo version DOI) | https://doi.org/10.5281/zenodo.17580283 |

---

## 📂 Repository Structure

- [**Code/**](Code/)  
  PP-GWAS implementation for HPC clusters (SLURM-ready).  
  Default outputs are written to [**test_site/**](test_site/).

- [**Data_Generation/**](Data_Generation/)  
  Scripts for simulating synthetic genotype/phenotype data with `pysnptools`.  
  Generated datasets are saved to [**test_site/**](test_site/) by default.

- [**REGENIE/**](REGENIE/)  
  Instructions to restructure synthetic data into REGENIE-supported formats and run REGENIE.

- [**Results/**](Results/)  
  `.txt` outputs from the experiments reported in the paper.

- [**local_run/**](local_run/)  
  Self-contained setup (Jupyter notebook + simple GUI) for running PP-GWAS locally on small datasets.

---

## 🧭 Pick a Workflow

- **Prepare data and run PP-GWAS locally (small data):** use [**local_run/**](local_run/).  
- **Prepare data and run PP-GWAS on a cluster:** use [**Code/**](Code/). Outputs go to [**test_site/**](test_site/).

- **Run REGENIE:** go to [**REGENIE/**](REGENIE/) and follow the steps there.  
- **Prepare data:** use [**Data_Generation/**](Data_Generation/); outputs appear in [**test_site/**](test_site/).

---

## Related methods

Several methods run genome-wide association studies across sites without pooling individual-level data. They differ mainly in the privacy technique and the threat model.

- **SF-GWAS** (Cho et al., Nature Genetics 2025) combines secure computation frameworks (homomorphic encryption and secure multiparty computation) with distributed algorithms, supports pipelines based on principal-component analysis or linear mixed models, and is demonstrated at biobank scale, including a UK Biobank cohort of 410,000 individuals.
- **S-GWAS** (Cho, Wu and Berger, Nature Biotechnology 2018) runs a GWAS protocol, including quality control and population-stratification correction, inside secure multiparty computation.
- **Meta-analysis** of per-site summary statistics is the common way consortia combine results without exchanging raw data.

How PP-GWAS differs: it uses randomized encoding inside a distributed framework instead of the cryptographic techniques that SF-GWAS and S-GWAS rely on, and the paper's security argument holds in an all-but-one semi-honest setting with one helper party. In the paper's experiments on real (dbGaP) and synthetic data it ran at twice the computational speed of comparable methods while using fewer resources. Its scope is quantitative phenotypes through stacked ridge regression on a linear mixed model; methods built on generalized linear mixed models also cover other trait types, and the cryptographic methods offer the formal guarantees of their own primitives. Which method fits depends on the trait, the scale and the trust assumptions of the consortium.

---

## 📝 Citation

- **Paper**
```bibtex
@article{swaminathan2025ppgwas,
  title   = {{PP-GWAS}: Privacy Preserving Multi-Site Genome-wide Association Studies},
  author  = {Swaminathan, Arjhun and Hannemann, Anika and {\"U}nal, Ali Burak and Pfeifer, Nico and Akg{\"u}n, Mete},
  journal = {Nature Communications},
  volume  = {16},
  pages   = {11030},
  year    = {2025},
  doi     = {10.1038/s41467-025-66771-z}
}
```
- **Code, v1.0**
```bibtex
@software{swaminathan2025code,
  author    = {Swaminathan, Arjhun and Hannemann, Anika and {\"U}nal, Ali Burak and Pfeifer, Nico and Akg{\"u}n, Mete},
  title     = {PP-GWAS: Privacy Preserving Multi-Site Genome-wide Association Studies, code},
  version   = {v1.0},
  publisher = {Zenodo},
  year      = {2025},
  doi       = {10.5281/zenodo.17580283},
  url       = {https://doi.org/10.5281/zenodo.17580283}
}
```

A `CITATION.cff` file in this repository gives the paper reference in machine-readable form.

---

## 📜 License

This project is released under the MIT License. See [LICENSE](LICENSE) for details.

---

## 📧 Contact for Questions
`arjhun.swaminathan@uni-tuebingen.de`, `mete.akguen@uni-tuebingen.de`
