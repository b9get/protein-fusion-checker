# Protein fusion checker

A website that allows you to physically see protein shapes. It also ranks where each
protein could be cut to join to another one. Instead of one value, it shows a range at
each spot.

**Live:** https://b9get.github.io/protein-fusion-checker/

---

## Why I built it

I tried AlphaFold and found it kind of hard to use, so I wanted to make something more
user friendly. I also wanted to really see the protein, and look around inside it. Mostly,
I just wanted to make something cool.

A structure viewer usually gives you a shape and a confidence colour, and stops there. This
one also ranks places to cut the protein, and tells you whether each one would still rank
that way if the scoring had been set up slightly differently.

## What it does

If you type a name into the searchbar, the website will first find the protein in UniProt
before scouring the AlphaFold database and pulling up a 3D model of the structure. The
different colors on the protein reflect how confident AlphaFold is for each part of the
protein. The large number on the screen is the percent of the chain that scores 70 or
above on that confidence. Additionally, the sequence and the 3D model are linked. If you
tap on a letter, it'll show up in the model, and vice versa: if you tap on the model,
it'll show up in the letters.

I think the most interesting part of this project is the **Fuse** panel. Fusing two
proteins essentially means that you cut each one and join the pieces. However, most
fusions fail because the cut went through something that was holding the fold together. So
the panel checks every position in the chain and scores it as a cut site on five
structural terms. After doing this, it reruns the entire ranking 240 times, with the
arbitrary parts of the scoring being shuffled. Each candidate gets its own median score, a
10th to 90th percentile band, and the percentage of runs in which it stayed in the top
three. If you add a second protein, the list becomes ranked pairs of cuts, scored run by
run against the same shuffled preferences.

## Method

### The five terms

Based on the five traits listed in the table below, each position within the chain gets a
value from 0 - 100 for how good a place it is to cut. This score only compares positions
within the same protein. The flexibility trait peaks at a confidence value of 70, since
anything much lower than this value just means the protein shape is unknown, and anything
much higher usually means this spot is rigid.

| Term | Weight | Measures | Reason |
|---|---|---|---|
| Contacts severed | 0.34 | Residue pairs that are close in space but ≥5 apart in sequence, and sit on opposite sides of the cut | A cut that separates residues currently touching each other tears the fold apart |
| Flexibility | 0.22 | Mean pLDDT in a window around the cut, scored to peak at 70 | Loops and linkers are the right place to cut. Cores are wrong, and so is pure guesswork |
| Burial | 0.18 | Neighbours within 10 Å | A buried cut site means the new chain ends would have to escape from inside the protein |
| Regular structure | 0.16 | Whether the position is inside a helix or a sheet, detected from Cα distance geometry | Cutting mid-helix removes the hydrogen bonding that holds it |
| Bulk | 0.10 | How far the cut is from either end of the chain | Both pieces have to be big enough to fold on their own |

### The 240 runs

The four parts that affect scoring are the choices of the weights, the contact distance,
the flexibility window, and the confidence values. Whenever a ranking runs, it runs 240
times, to see which cut sites still rank well when those choices change. On every run,
each of these four values changes. Additionally, the confidence values shift more where
AlphaFold is less sure.

- **weights** — each nominal weight multiplied by `exp(N(0, 0.4))` and renormalised, so
  the five terms trade places in importance from run to run
- **contact radius** — 7, 8, 9, 10 or 11 Å
- **flexibility window** — ±3, ±5 or ±7 residues
- **confidence jitter** — each residue's pLDDT perturbed by a normal draw scaled by
  `(100 − pLDDT) / 5`, so a residue the model rates 95 barely moves and one it rates 50
  moves by about 10 either way

Each run gives a full ranking, and the range shown for each cut site goes from the 10th to
the 90th percentile of its score across the 240 runs. Stability is the percentage of runs
where that specific site, or one within 4 positions of it, made the top three. Suggested
sites are at least 8 positions apart, since sites right next to each other are basically
the same. Finally, shuffling is fixed, so the page doesn't change its answer even if it
reloads.

### What the stability figure is and isn't

To expand more on the stability number, it measures whether a cut site can hold its rank
when the arbitrary choices change. It's not a probability that measures how well the
fusion between two proteins would work. Instead, if a candidate is at 100%, that means it
stays in the top three even when the other choices change. Meanwhile, if a candidate is at
5%, that means the site only ranked well under a few sets of choices, so changing them
drops it out of the top three. For example, on lysozyme, the top site holds 100% of the
runs, and 5 of the 8 candidates sit under 5%. Meanwhile, on DNA topoisomerase I, 4 of the
8 candidates fall below 1%, which means that each of those positions ranked top 3 in two
runs at most. So their ranking tells you more about the scoring choices than the protein
structure itself.

### Performance

The performance is all client side, which means the scoring runs in your browser and not
on a server. The slowest part of this website is measuring the distance between every pair
of positions in the protein. However, the 240 runs themselves are still fast because once
the distances are measured, they're able to be reused. For example, in one test, this took
29 milliseconds for a protein with 147 positions and 78 milliseconds for one with 765.

## Limitations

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
app. UniProt and AlphaFold DB for data, both CC BY 4.0.

## What I'd do next

- **Fold the fused protein.** Right now this only scores where to cut. The next step is
  running the joined sequence through a real folding model (Boltz-2) on a hosted GPU.
- **Show the PAE between the two halves.** That's the model's error estimate for how they
  sit relative to each other, and it's what you need to judge the fused shape.
- **Fix the end-of-chain problem.** The bulk term is too weak, so a cut two residues from
  the end can come out on top.

## Fun Easter eggs

- The sci-fi alien look came from the Jackbox game Push the Button.
- Try: kryptonite. Or vibranium. Something fun shows up.
- The stars are your protein. Each speck is one position along the amino acid chain,
  brighter where the model is more confident about it. Move your cursor near them.
- Up, up, down, down, left, right, left, right, B, A.

## Licence and disclaimer

The code is under the [MIT licence](LICENSE). The protein data comes from UniProt and
AlphaFold DB and stays under CC BY 4.0.

Not for medical decisions. Not a substitute for experimental structure determination.
