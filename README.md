# mRNA Geometry Lab

A Rust prototype that uses `erdos-unit-distance` templates to inspect public mRNA
sequence-feature datasets.

The app fetches the public CodonBERT mRNA stability CSV, computes simple sequence
features, and searches for local clusters whose normalized feature-space shape
resembles certified unit-distance templates.

This is an optimization/search demo, not a biological claim.

## Run

Generate browser data:

```bash
cargo run
```

Serve the browser view:

```bash
python3 -m http.server 8770 --bind 127.0.0.1 --directory web
```

Open:

```text
http://127.0.0.1:8770
```

## What The Matches Mean

Each mRNA record becomes a point in a simple feature space:

- x-axis: GC fraction
- y-axis: measured stability value
- additional search features: U fraction, purine fraction, dinucleotide entropy, length

The matcher ranks small local neighborhoods whose normalized pairwise-distance
pattern looks similar to a unit-distance template.

Lower score means a closer geometric shape match. It does not mean the sequence is
better, safer, or more effective.
