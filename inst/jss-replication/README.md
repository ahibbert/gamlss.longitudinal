# Package simulation example

For paper replication, open `START-HERE.md` on the
[v17 release](https://github.com/ahibbert/gamlss.longitudinal/releases/tag/paper-replication-v17).
The release includes the pinned source, analysis inputs, and reviewer runner.

The installed package also ships an optional coverage simulation. Run it from
a writable working directory:

```r
source(system.file("jss-replication", "run-replication.R", package = "gamlss.longitudinal"))
```

This writes coverage results and session information to `results/jss-replication/`.
Use the v17 reviewer archive for the paper profiles and manuscript outputs.
