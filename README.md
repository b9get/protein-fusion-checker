# Where to cut it

A browser tool for looking at a predicted protein structure, seeing how much of it the
model actually believes, and finding the places in the chain you could cut it to fuse it
to something else — with a range and a stability figure on every candidate instead of a
single confident-looking number.

**Live:** https://b9get.github.io/protein-fusion-checker/

No build step, no backend, no API keys. One HTML file and a folder of saved structures.

---

## Why I built it

**[JAYNA — your words here. What pulled you to this problem? A couple of honest sentences
is better than a paragraph. Something along the lines of: what you were reading about,
what annoyed you about the tools that exist, or what you wanted to be able to see.]**

What I could see was that every structure viewer shows you a shape and a confidence
colour, and then stops. None of them tell you whether the thing they just ranked for you
would still be ranked that way if you had made slightly different choices while building
the ranking. That gap is the whole point of this.

## What it does

Type an enzyme name. It finds the protein in UniProt, pulls the already-folded structure
from the AlphaFold Protein Structure Database, and draws it in 3D coloured by the model's
own per-residue confidence (pLDDT). The headline number is the share of the chain the
model rates 70 or above. The sequence is linked to the structure in both directions — tap
a letter to find it in space, tap the structure to find the letter.

The part I actually care about is the **Fuse** panel. Fusing two proteins means cutting
each one and joining the pieces, and most fusions fail because the cut went through
something that was holding the fold together. So the panel walks every position in the
chain, scores it as a cut site on five structural terms, and then re-runs the entire
ranking 240 times with the arbitrary parts of the scoring shuffled. Every candidate comes
out with a median score, a 10th-to-90th-percentile band, and the percentage of runs in
which it stayed in the top three. Add a second protein and the list becomes ranked pairs
of cuts, scored run by run against the same shuffled preferences.

## Method

### The five terms

Each position `k` in the chain gets a score from 0 to 100, built from five things read off
the predicted structure. All five are normalised against the 90th percentile of the same
chain, so the score is a comparison *within* one protein and means nothing across
proteins.

| Term | Weight | What it measures | Why it matters |
|---|---|---|---|
| Contacts severed | 0.34 | Residue pairs that are close in space but ≥5 apart in sequence, and sit on opposite sides of the cut | A cut that separates residues currently touching each other tears the fold apart |
| Flexibility | 0.22 | Mean pLDDT in a window around the cut, scored to peak at 70 | Loops and linkers are the right place to cut. Cores are wrong, and so is pure guesswork |
| Burial | 0.18 | Neighbours within 10 Å | A buried cut site means the new chain ends would have to escape from inside the protein |
| Regular structure | 0.16 | Whether the position is inside a helix or a sheet, detected from Cα distance geometry | Cutting mid-helix removes the hydrogen bonding that holds it |
| Bulk | 0.10 | How far the cut is from either end of the chain | Both pieces have to be big enough to fold on their own |

The flexibility term is the one that needed thought. A naive version rewards low
confidence, which is wrong: a region the model rates 30 isn't known to be a loop, it's
just unknown. So the term peaks at pLDDT 70 — confident enough that the model believes
it, floppy enough that it isn't a packed core — and falls off in both directions.

### The 240 runs

Four things in that scoring are judgement calls, not measurements: the five weights, the
distance that counts as a "contact", the window width used for flexibility, and the
confidence values themselves. So the whole ranking runs 240 times, and each run draws its
own:

- **weights** — each nominal weight multiplied by `exp(N(0, 0.4))` and renormalised, so
  the five terms trade places in importance from run to run
- **contact radius** — 7, 8, 9, 10 or 11 Å
- **flexibility window** — ±3, ±5 or ±7 residues
- **confidence jitter** — each residue's pLDDT perturbed by a normal draw scaled by
  `(100 − pLDDT) / 5`, so a residue the model rates 95 barely moves and one it rates 50
  moves by about 10 either way

That last one is the bit I like. The noise added is the model's own uncertainty, not an
arbitrary number I picked.

Each run produces a complete ranking. A candidate's reported band is the 10th to 90th
percentile of its score across the 240 runs, and its stability figure is the percentage
of runs in which it, or a position within 4 residues of it, was in that run's top three.
Neighbouring positions in the same loop are the same answer, not ten answers, so
candidates are kept at least 8 apart and nearby positions count toward each other's
stability.

The seed is fixed at 7, so the page gives the same answer every time you load it.

### What the stability figure is and isn't

It measures whether a cut site holds its rank when the arbitrary choices change. It is not
a probability that the fusion works. A candidate at 100% means the structure is saying it
clearly; a candidate at 5% means my scoring was saying it, and a slightly different
scoring wouldn't have. On lysozyme the top site holds 100% of runs and five of the eight
candidates sit under 5% — the list is one real answer and seven artefacts, and without
this column you'd read it as eight ranked options. On DNA topoisomerase I, four of the
eight candidates fall below 1%.

### Performance

All client-side. The expensive part is the all-pairs distance pass, done once per protein
with a difference array so that all five contact radii are accumulated in the same sweep;
the 240 runs are then cheap because they only re-weight precomputed terms. Measured on
this machine: 29 ms for 147 residues, 78 ms for 765.

## What it doesn't do

- **It does not fold the chimera.** It reads each protein's own predicted structure. A
  good cut means you probably won't wreck either half — not that the fusion folds, and not
  that it functions. Predicting the fused structure needs a real model on a GPU and a
  pairwise error estimate (PAE) between the two halves, which this page has neither of.
- **It favours chain termini more than it should.** On glucokinase the top-ranked site is
  after residue 463 of 465, which severs nothing because there's nothing there to sever.
  The bulk term is meant to penalise this and at weight 0.10 it doesn't do so hard enough.
  A cut 2 residues from the end is not a fusion joint, and I'd fix this before anything
  else.
- **pLDDT is not correctness.** It's the model's confidence in local geometry, and it says
  nothing about whether two distant domains are positioned correctly relative to each
  other. Try topoisomerase, where a quarter of the chain is effectively guesswork.
- **Secondary structure is approximated** from Cα spacing rather than hydrogen bonding —
  no DSSP in the browser — so helix and sheet assignment is roughly right, not exactly
  right.
- **No cofactors.** Metals, ligands and partner proteins aren't in the AlphaFold model, so
  a site that looks exposed may in reality be covered by something that isn't drawn.

## Running it

Clone and open `index.html`. That's it.

```
git clone https://github.com/b9get/protein-fusion-checker.git
cd protein-fusion-checker
open index.html          # or: python3 -m http.server 8000
```

Two modes, decided at load:

- **Opened as a file, or served from a normal host** — searches all of UniProt and pulls
  structures from AlphaFold DB live.
- **Embedded somewhere that blocks outbound requests** — falls back to the 15 structures
  saved in `data/`, so the page still works with no network.

### Layout

```
index.html        the whole application
data/library.json the 15 saved proteins and their metadata
data/*.txt        saved AlphaFold mmCIF structures
```

### Built with

3Dmol.js 2.5.5 for the structure view, with its mouse handling replaced — the default
turned twice as fast vertically as horizontally and zoomed the opposite way from every map
app. UniProt and AlphaFold DB for data, both CC BY 4.0. No framework, no bundler.

## What I'd do next

**[JAYNA — yours. A few candidates from what's actually half-built, pick the ones you
mean and cut the rest:**

- **hook the fusion up to a real folding model (Boltz-2 on a hosted GPU) and show the PAE
  between the two halves, which is the number that actually answers "did this work"**
- **fix the terminal-cut problem in the bulk term**
- **let the user drag the five weights and watch the ranking move, so the uncertainty is
  something you feel rather than read**
- **host it properly so live search works on a phone]**

## Honesty note

I designed this, chose the scoring terms, decided what the uncertainty layer should
measure, and wrote the explanations. I used AI tooling while building it, the way most
people now do. I can explain any part of the method and defend the choices in it.

## Licence and disclaimer

**[JAYNA — pick a licence. MIT is the normal choice for something like this.]**

Not for medical decisions. Not a substitute for experimental structure determination.
