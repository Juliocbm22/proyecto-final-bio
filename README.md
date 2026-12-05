# From FASTQ to GWAS: Pipeline Bioinformático Automatizado en *Saccharomyces cerevisiae*

Pipeline bioinformático modular, automatizado y reproducible implementado en **Snakemake** utilizando datos genómicos y fenotípicos reales del proyecto **1002 Yeast Genomes** (*Peter et al., 2018, Nature*). Procesa los **16 cromosomas nucleares** de *Saccharomyces cerevisiae* (~12 Mb, ensamblaje de referencia S288C R64, `GCF_000146045.2`) desde datos crudos de secuenciación hasta el estudio de asociación de genoma completo (GWAS).

---

## 1. Arquitectura del Proyecto (Dos Ramas)

El pipeline implementa **15 módulos** organizados en dos ramas independientes que convergen en el análisis GWAS y la visualización:

- **Rama A — Procesamiento desde FASTQ (10 cepas de `ERP014555`):** descarga de lecturas *paired-end* desde ENA (`CDA`, `AMG`, `CCP`, `CMF`, `CIC`, `CDP`, `ACS`, `CLK`, `AFL`, `API`), control de calidad con `fastp`, alineamiento contra los 16 cromosomas nucleares con `bwa mem` (con *read groups* `@RG` `SM`), procesamiento BAM con `samtools`, llamado conjunto de variantes con `bcftools mpileup/call`, normalización/filtrado y anotación funcional con `SnpEff`. Incluye además una regla opcional de GWAS exploratorio (`exploratory_gwas`).
- **Rama B — GWAS Poblacional (1,011 cepas publicadas):** filtrado a los 16 cromosomas nucleares (`1011GWASMatrix.tar.gz`), control de calidad poblacional con `PLINK 2`, *LD pruning* y análisis de componentes principales (`PCA`), validación estricta 1-a-1 de correspondencia genotipo–fenotipo–covariables (`scripts/match_samples.py`), regresión lineal ajustada por los primeros 3 PCs para el fenotipo cuantitativo **`YPDCUSO410MM`** (crecimiento normalizado en YPD con 10 mM de $\text{CuSO}_4$), visualización e interpretación biológica.

### Módulos del Pipeline (15 Módulos)

| Día | N.º | Módulo | Archivo | Función |
|---|---|---|---|---|
| **Día 1** | 1 | `prepare_samples` | `modules/preprocessing/prepare_samples.smk` | Selección y mapeo verificado de 10 cepas (`ERP014555`) |
| **Día 1** | 2 | `download_fastq` | `modules/preprocessing/download_fastq.smk` | Descarga de archivos FASTQ *paired-end* |
| **Día 1** | 3 | `prepare_reference` | `modules/preprocessing/prepare_reference.smk` | Descarga e indexado de S288C R64 (16 cromosomas nucleares + GFF3) |
| **Día 1** | 4 | `read_qc` | `modules/preprocessing/read_qc.smk` | Control de calidad y *trimming* con `fastp` (Q20, $\ge 50$ bp) |
| **Día 1** | 5 | `alignment` | `modules/alignment/alignment.smk` | Alineamiento con `BWA-MEM` y `@RG` (`SM`) |
| **Día 1** | 6 | `bam_processing` | `modules/alignment/bam_processing.smk` | `fixmate`, `sort`, `markdup`, `index`, `flagstat` y `coverage` |
| **Día 2** | 7 | `joint_variant_calling` | `modules/variants/joint_variant_calling.smk` | Llamado conjunto diploide (`bcftools mpileup` + `call`) |
| **Día 2** | 8 | `filter_variants` | `modules/variants/filter_variants.smk` | Normalización, `DP>=5`, `GQ>=20`, `QUAL>=30`, SNPs bialélicos |
| **Día 2** | 9 | `annotate_variants` | `modules/variants/annotate_variants.smk` | Anotación funcional con `SnpEff` |
| **Día 3** | 10 | `prepare_published_genotypes` | `modules/gwas/prepare_published_genotypes.smk` | Extracción y selección de los 16 cromosomas nucleares |
| **Día 3** | 11 | `population_qc` | `modules/gwas/population_qc.smk` | Filtrado poblacional (`MAF>=0.05`, `MAC>=5`, `mind/geno<=0.10`) |
| **Día 3** | 12 | `pca` | `modules/gwas/pca.smk` | *LD pruning* (`50 5 0.2`) y cálculo de 10 PCs |
| **Día 3** | 13 | `match_samples` | `modules/gwas/match_samples.smk` | Integración y validación estricta `one_to_one` (`match_samples.py`) |
| **Día 3** | 14 | `gwas` | `modules/gwas/gwas.smk` | GWAS lineal ajustado por PC1–PC3 (`PLINK 2 --glm`) |
| **Día 3** | 15 | `report_results` | `modules/gwas/report_results.smk` | Generación de 6 gráficos, tabla Top-10 y métricas (`visualize_results.py`) |

---

## 2. Estructura del Repositorio

```text
├── Snakefile
├── config/
│   ├── config.yaml
│   ├── samples.tsv
│   └── sample_id_mapping.tsv
├── modules/
│   ├── preprocessing/
│   ├── alignment/
│   ├── variants/
│   └── gwas/
├── scripts/
│   ├── prepare_samples.py
│   ├── match_samples.py
│   └── visualize_results.py
├── environments/
│   └── environment.yml
├── docs/
│   ├── dag_day1.svg
│   ├── dag_day2.svg
│   └── dag_day3.svg
└── results/
    ├── figures/
    ├── gwas/
    └── population/
```

---

## 3. Instrucciones de Ejecución

### Requisitos e Instalación
Crear el entorno Conda con todas las dependencias bioinformáticas:
```bash
conda env create -f environments/environment.yml
conda activate yeast-gwas-pipeline
```

### Validación y Ejecución
1. **Simulación (*dry-run*) del pipeline completo:**
   ```bash
   snakemake --dry-run
   ```
2. **Ejecución por etapas progresivas:**
   ```bash
   # Día 1: Adquisición, QC y alineamiento (Rama A)
   snakemake --cores 4 day1

   # Día 2: Llamado, filtrado y anotación de variantes (Rama A)
   snakemake --cores 4 day2

   # Día 3: GWAS poblacional, integración y visualización (Rama B)
   snakemake --cores 4 day3

   # Pipeline completo (Rama A + Rama B)
   snakemake --cores 4 all

   # GWAS exploratorio opcional sobre las 10 cepas desde FASTQ
   snakemake --cores 4 exploratory_gwas
   ```
3. **Generación de diagramas DAG:**
   ```bash
   snakemake --forceall --dag day1 | dot -Tsvg > docs/dag_day1.svg
   snakemake --forceall --dag day2 | dot -Tsvg > docs/dag_day2.svg
   snakemake --forceall --dag all  | dot -Tsvg > docs/dag_day3.svg
   ```

---

## 4. Diagramas DAG Progresivos

| Día 1 (6 módulos) | Día 2 (9 módulos) | Día 3 (15 módulos) |
|---|---|---|
| ![DAG Día 1](docs/dag_day1.svg) | ![DAG Día 2](docs/dag_day2.svg) | ![DAG Día 3](docs/dag_day3.svg) |

---

## 5. Resultados Obtenidos (Rama B — GWAS Poblacional)

Se ejecutó el flujo completo de GWAS poblacional (`snakemake --cores 4 day3`) sobre los datos reales de *1002 Yeast Genomes* para el fenotipo **`YPDCUSO410MM`** (tolerancia a sulfato de cobre 10 mM):

- **Control de calidad poblacional:** de **83,794** variantes iniciales publicadas, **82,869** pertenecen a los 16 cromosomas nucleares (1–16) y **82,721** SNPs bialélicos superaron los filtros (`MAF >= 0.05`, `MAC >= 5`, *missingness* $\le 10\%$) en **1,008** cepas.
- **Integración genotipo–fenotipo (`match_samples.py`):** validación `one_to_one` superada (`PASSED`). Se intersectaron **968** cepas con genotipo, fenotipo válido y covariables PCA (**40** cepas excluidas por ausencia de dato fenotípico).
- **Resultados GWAS (`PLINK 2 --glm`):** se evaluaron $M = 82{,}721$ SNPs con umbral de Bonferroni $\alpha_{\text{corr}} = 0.05 / 82{,}721 = 6.0444 \times 10^{-7}$ ($-\log_{10}(p) = 6.219$). Se identificaron **424** SNPs por encima del umbral de Bonferroni, con una variante líder en el cromosoma XIV (`XIV:179537:2:1`, `rs64084`, $p = 1.70 \times 10^{-16}$, $\beta = -0.2018$) y un factor de inflación genómica $\lambda_{GC} = 2.9704$.

### Figuras Generadas

| 1. Retención de variantes (QC) | 2. Contexto genómico / funcional |
|---|---|
| ![Variant Filtering](results/figures/01_variant_filtering.png) | ![Functional Consequences](results/figures/02_functional_consequences.png) |

| 3. Estructura poblacional (PCA) | 4. Manhattan Plot (16 cromosomas) |
|---|---|
| ![PCA](results/figures/03_pca_population.png) | ![Manhattan Plot](results/figures/04_manhattan_plot.png) |

| 5. QQ Plot | 6. Genotipo vs. Fenotipo (variante líder) |
|---|---|
| ![QQ Plot](results/figures/05_qq_plot.png) | ![Genotype vs Phenotype](results/figures/06_genotype_vs_phenotype.png) |

### Top 10 Variantes Asociadas (`YPDCUSO410MM`)

| Variant ID | rsID | Cromosoma | Posición | Beta | P-value | Contexto / Gen (R64 GFF3) |
|---|---|---|---|---|---|---|
| `XIV:179537:2:1` | `rs64084` | XIV | 179,537 | -0.2018 | `1.70e-16` | Downstream (`RAD50`) |
| `VI:76160:2:1` | `rs22902` | VI | 76,160 | -0.2246 | `3.18e-15` | Downstream (`HAC1`) |
| `X:66411:2:1` | `rs38588` | X | 66,411 | 0.1880 | `4.34e-14` | Genic (`UBP12`) |
| `XIV:300017:2:1` | `rs64993` | XIV | 300,017 | 0.1954 | `4.82e-14` | Downstream (`PBR1`) |
| `XV:352665:2:1` | `rs71130` | XV | 352,665 | 0.1807 | `1.64e-13` | Genic (`AUS1`) |
| `XI:584994:2:1` | `rs47767` | XI | 584,994 | -0.2115 | `3.13e-13` | Downstream (`MSA2`) |
| `XV:353226:2:1` | `rs71134` | XV | 353,226 | 0.1789 | `3.62e-13` | Genic (`AUS1`) |
| `XIII:536393:2:1` | `rs59736` | XIII | 536,393 | 0.1279 | `1.45e-12` | Genic (`REC114`) |
| `XV:347793:2:1` | `rs71086` | XV | 347,793 | 0.2012 | `1.55e-12` | Intergenic |
| `XV:356119:2:1` | `rs71153` | XV | 356,119 | 0.1609 | `1.92e-12` | Downstream (`YOR011W-A`) |

---

## 6. Interpretación Biológica y Limitaciones

1. **Genes candidatos prioritarios (SGD / S288C R64):**
   - **`RAD50`** (*chr XIV*): Subunidad del complejo MRX (Mre11–Rad50–Xrs2) esencial en la reparación de roturas de doble cadena del ADN y respuesta al daño oxidativo. El exceso de $\text{Cu}^{2+}$ genera especies reactivas de oxígeno (ROS) mediante reacciones tipo Fenton, por lo que variantes asociadas a la reparación del ADN son biológicamente consistentes con la tolerancia a cobre.
   - **`HAC1`** (*chr VI*): Factor de transcripción maestro de la respuesta a proteínas mal plegadas (*Unfolded Protein Response*, UPR) en el retículo endoplasmático, vía activada ante estrés por metales pesados.
   - **`AUS1`** (*chr XV*): Transportador ABC de membrana plasmática implicado en la captación de esteroles y el mantenimiento de la integridad de la membrana bajo estrés químico.
2. **Estructura poblacional e inflación genómica ($\lambda_{GC} = 2.97$):** Como se observa en el QQ plot y en el PCA (donde PC1–PC3 explican 32.4%, 12.3% y 10.5% de la varianza entre los distintos clados de *S. cerevisiae*), el ajuste mediante regresión lineal con únicamente 3 componentes principales no controla por completo el parentesco críptico (*kinship*) ni la fuerte estructura clonal de la especie. En consecuencia, las variantes con menor valor *p* deben interpretarse como **loci priorizados exploratorios** que requerirían validación mediante modelos lineales mixtos (LMM con matriz de parentesco).
3. **Rama A vs. Rama B:** La rama desde FASTQ (10 cepas) valida de extremo a extremo la identificación de variantes y su anotación funcional, pero posee potencia estadística limitada para un GWAS independiente; por ello el análisis de asociación principal se apoya en la cohorte poblacional de 968 cepas emparejadas.
