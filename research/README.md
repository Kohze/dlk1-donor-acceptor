# Donor choice predicts distal splice acceptor use within fetal liver cells and across mouse Dlk1 RNA datasets

The fetal liver and broad project analyses now form one paper. The primary evidence concerns the association conditional on donor choice. The change attributable to donor usage also depends on donor abundance. Figure 10 uses the project and run tables in source_data/additional. Reciprocal cultures and the IG-TRE dosage reconstruction test distinct questions. The dosage data cannot assign an allele to a junction in a fetal cell. Earlier analyses are grouped under liver and projects.

Run the following commands from this directory with Python 3.11 in a separate environment.

    python -m pip install -r requirements.txt
    python -B replay.py

The replay uses a temporary directory to check selected integrative comparisons and regenerate pool.pdf. It starts from packaged tables and checks the regenerated values against source_data/additional. Some acquisition scripts require the original workspace layout or external databases. The original renders used Arial. Font changes may affect pixel comparisons.

The source_data directory contains the study-specific tables, methods and source records. The figures directory contains vector artwork. Original sequencing archives remain at their public accessions. Consult the accession records and the primary studies when reusing external data.

The IG-TRE workbook is from Weinberg-Shukron et al. (2026), [Nature Communications](https://doi.org/10.1038/s41467-026-77129-4), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived tables are secondary analyses.
