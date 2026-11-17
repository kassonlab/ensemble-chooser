# `01_selection/pick_random_proteins.py`

## Summary

Prints protein names picked at random from `01_selection/BMRB_proteins.txt`
(185 UniProt IDs, one per line). The proteins in this study were selected
with it.

## How it works

1. Counts the lines (candidate names) in `BMRB_proteins.txt`, which is read
   from the script's own folder.
2. 100,000 times: picks a random line number between 1 and the number of
   lines, and prints the name on that line.

Picks are independent, so a name can appear more than once. No random seed is
set, so every run gives a different list.

**Quirk kept from the original:** the line numbers start at 1 but are used as
0-based positions. The first name in the list can therefore never be picked,
and picking the last number stops the script with an `IndexError`.

## How to run

```bash
python 01_selection/pick_random_proteins.py
```

## Ported from

`bioemu_sim/rand_prot.py`. Changes: the list is `BMRB_proteins.txt` next to
the script instead of an absolute cluster path, and the names are more
descriptive. The logic is unchanged.
