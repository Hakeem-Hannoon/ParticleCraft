# Fir acceptance test: hardware, resources and timing

Job **1859237**, tested on 2026-11-01 21:04:25 CST (Regina). Application acceptance, exact continuation, collection and figure generation passed.

## Execution environment

| Item | Recorded value |
|---|---|
| Cluster and nodes | Fir; node-a, node-b |
| Node processor | AMD EPYC 9655 96-Core Processor |
| Node topology | 2 sockets; 96 cores/socket; 1 hardware thread/core |
| CPUs allocated to the test | 1 per allocation |
| Numerical threads requested | 1 |
| Memory requested | 1 GiB per allocation |
| Time limit | 10 minutes per allocation; one planned requeue |
| Compiler | gcc (Gentoo 12.3.1_p20230526 p2) 12.3.1 20230526 |
| Build flags | -O3 -std=c99 -Wall -Wextra; linked with -lm |
| Python | 3.11.5 |
| Operating system | Linux-5.14.0-687.29.1.el9_8.x86_64-x86_64-AMD_EPYC_9655_96-Core_Processor-with-glibc2.37 |
| Slurm version | slurm 26.05.4 |

The node has 192 logical CPUs; the test received one CPU. The requested 1 GiB is the resource reservation. Measured resident memory is reported separately below. Hardware was recorded on the compute node; compiler/source information was saved at build time.

## Timing from recorded events

| Interval | Seconds | Minutes |
|---|---:|---:|
| Submission to first Python batch entry | 119.36 | 1.99 |
| First batch entry through deliberate checkpoint | 193.33 | 3.22 |
| Checkpoint to resumed Python batch entry | 2047.31 | 34.12 |
| Resumed batch entry through verification PASS | 45.36 | 0.76 |
| Submission through verification PASS | 2405.35 | 40.09 |

These intervals use saved epoch timestamps. The first includes initial queueing and module/startup time. The checkpoint-to-resumption interval includes requeue handling, scheduler waiting and module/startup time. The final interval ends at application PASS, before archive completion, download and local plotting. It is not the final Slurm elapsed-time record.

## Numerical execution times

For each pair setting, 256 paths were executed with N=2, d=3, T=2, refinement level 3 and eight coordinate-sampling targets. The elapsed time in the trajectory routine includes coordinate output and filesystem synchronization. CPU time is measured separately around the C simulation calls. Python process-launch overhead, compilation, queueing, archive creation, transfer and MATLAB are outside these trajectory measurements.

| kappa | Paths | Mean elapsed seconds | Median elapsed seconds | 90th percentile seconds | Mean CPU seconds | Mean steps |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 256 | 0.180594 | 0.176848 | 0.243869 | 0.002624 | 392.41 |
| 4 | 256 | 0.190857 | 0.185333 | 0.256198 | 0.002836 | 419.15 |
| 6 | 256 | 0.178126 | 0.176601 | 0.235852 | 0.002809 | 394.71 |

The 90th percentile uses the nearest-rank definition. Each physical path is counted once using cost_primary=1; additional subset rows do not multiply its cost. The two restart attempts retain their individual process times. A resumed path's physical_path_wall_seconds is cumulative, whereas its final metadata CPU measurement covers the final invocation. The CSV retains both measurements with explicit names.

## Slurm accounting and memory

Raw accounting is saved in RAW_ACCOUNTING.json and slurm_accounting.csv. Times returned by sacct were requested in UTC. Memory fields were requested in KiB (K), with any per-CPU/per-node suffix retained.

| Job/step | State | Exit | Elapsed seconds | CPUs | MaxRSS | TotalCPU | Nodes |
|---|---|---|---:|---:|---:|---|---|
| 1859237_0 | REQUEUED | 0:0 | 194 | 1 | unavailable | 00:11.196 | node-a |
| 1859237_0.batch | CANCELLED | 0:15 | 194 | 1 | 93700K | 00:11.196 | node-a |
| 1859237_0.extern | COMPLETED | 0:0 | 194 | 1 | unavailable | 00:00:00 | node-a |
| 1859237_0 | COMPLETED | 0:0 | 84 | 1 | unavailable | 00:03.859 | node-b |
| 1859237_0.batch | COMPLETED | 0:0 | 84 | 1 | 90112K | 00:03.859 | node-b |
| 1859237_0.extern | COMPLETED | 0:0 | 84 | 1 | unavailable | 00:00:00 | node-b |

MaxRSS is the largest resident-memory measurement among tasks of that job step, as recorded by Slurm. A blank field is unavailable; a zero may reflect an unsupported accounting metric. The batch-step measurement includes the test harness and its child processes, including compilation/tests where present. It is not an isolated memory benchmark of a single trajectory.

Parent-job and child-step rows must not be added together. Requeue history may be incomplete in the accounting database; the two batch-entry records and per-attempt records remain the independent source for the complete continuation timeline.

## Reproducible evidence

- ACCEPTANCE.json: compute-node lscpu output and scheduler resource record.
- NATIVE_PASSED.json and BUILD.json: compiler, OS, executable and source hashes.
- ALLOCATIONS.json and per-path ATTEMPTS.json: hosts, invocation identities and timestamps.
- events.csv and events.csv.meta.json: step counts, elapsed times and CPU times.
- telemetry/per_trajectory.csv and TELEMETRY.json: machine-readable summary.
- DOWNLOAD_MANIFEST.json: checksums of the original downloaded evidence.

Definitions of Slurm memory/accounting fields: https://slurm.schedmd.com/sacct.html
