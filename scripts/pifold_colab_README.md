# PiFold + AlphaFold (Colab pipeline)

This project now includes a Colab-friendly pipeline script:

- `scripts/pifold_colab_pipeline.py`

It is intended for inverse protein folding / sequence design from AlphaFold structures (for example proteins in the *Solanum aethiopicus* Arp2/3 complex).

## What it does

1. Clones and installs PiFold (optional step).
2. Downloads AlphaFold PDB files from UniProt accessions.
3. Runs PiFold inverse folding on each downloaded structure.
4. Writes a manifest (`run_manifest.json`) with inputs and commands.

## Google Colab usage

```bash
# In a Colab cell:
!python scripts/pifold_colab_pipeline.py \
  --uniprot_ids Q9M1W6,Q9S7I2 \
  --workspace /content/pifold_workspace \
  --num_samples 16 \
  --temperature 0.15
```

If PiFold is already installed/cloned, use:

```bash
!python scripts/pifold_colab_pipeline.py \
  --uniprot_ids Q9M1W6 \
  --skip_install \
  --pifold_repo /content/PiFold
```

## Notes for Arp2/3 in *Solanum aethiopicus*

- Collect the relevant UniProt IDs for each Arp2/3 subunit you want to redesign.
- Pass them as comma-separated values in `--uniprot_ids`.
- AlphaFold URLs are resolved as:
  - `https://alphafold.ebi.ac.uk/files/AF-<UNIPROT>-F1-model_v4.pdb`

## Outputs

Under `--workspace`:

- `pdbs/` downloaded structures.
- `outputs/<UNIPROT>/` PiFold results per target.
- `run_manifest.json` run metadata.

## Caveat

PiFold command-line entrypoints may vary by repository version. The script attempts common inference entrypoints and reports detailed error messages if arguments need adjustment.
