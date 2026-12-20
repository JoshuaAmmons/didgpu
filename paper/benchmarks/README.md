# Benchmarks

`run.R` times didgpu and the packages it follows on the same simulated panels,
each job in its own R process, and skips jobs that already have a result.
`worker.R` is one job. `summarise.R full` writes `results.csv`: time (median,
minimum, maximum over the runs), the ratio to the reference (`vs_ref`), the
largest difference between the estimates, and the peak memory the process
committed (`peak_gb`).

    Rscript run.R          # from this folder; takes about a night
    Rscript summarise.R full

A job is stopped after 20 minutes or at 36 GB. Some calls to DIDmultiplegtDYN
reserve tens of gigabytes: on Windows, `capped.ps1 44 <script.sh>` puts a hard
limit on the whole run.
