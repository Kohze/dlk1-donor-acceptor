# The upstream Dlk1 splice donor preferentially joins the distal acceptor pair in fetal mouse liver RNA

Robin Gounder (Vaionex Corporation) and Samuel Schmidt (Vaionex Corporation and Cornell University)

[Read the paper](Dlk1_donor_acceptor/article.pdf) | [LaTeX source](Dlk1_donor_acceptor/article.tex) | [Data and reproduction instructions](Dlk1_donor_acceptor/README.md)

The [source-data folder](Dlk1_donor_acceptor/source_data) includes the sorting-gate analysis, footprint counts, individual footprint inserts and donor scores. This manuscript was revised on 5 December 2026. The [companion study](https://github.com/kohze/dlk1-transcript-ends) examines how transcript-end annotation changes inferred splice-acceptor usage.

To verify the distributed files, run the following command from the repository root in Git Bash or a shell with GNU coreutils.

```sh
cd Dlk1_donor_acceptor && sha256sum --quiet -c SHA256SUMS.txt
```
