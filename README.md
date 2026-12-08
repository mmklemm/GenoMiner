# GenoMiner

Pulls Ensembl VEP, gnomAD, UniProt, GTEx, STRING, ClinVar, HPO, OMIM cross-references, and AlphaGenome Atlas scores for a variant or gene.

## Install

AlphaGenome is installed with GenoMiner. You still need your own AlphaGenome API key (one per user).

```bash
pip install .
```

Or, without installing the command names:

```bash
pip install -r requirements.txt
python genominer_gui.py
```

Request a free non-commercial key at https://alphagenome.google/api and paste it into the AlphaGenome box in the window. The key is saved in `~/.genominer/config.json` on that computer. It is not stored in this repository.

## Run

```bash
genominer-gui
genominer --mode protein --gene BRAF --protein V600E
```
