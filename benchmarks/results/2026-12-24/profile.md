# Where the Rust decoder spends its time

Output of `benchmarks/profile_rust.py --seconds 5` at commit `b43128f`, on the machine described in [summary.md](summary.md). Each heading gives the remaining options. Shares come from sampling the CPU clock.

## --distance 17 --probability 0.001 --growth weighted

```json
{"options": {"noise": "code_capacity", "distance": 17, "probability": 0.001, "growth": "weighted", "shots": 4000, "seconds": 5.0, "seed": 20261224}, "samples": 15700, "work_per_shot": {"defects": 2.3345, "odd_clusters": 2.3345, "final_clusters": 1.158, "growth_iterations": 2.3405, "half_edges_grown": 9.362, "merges": 1.19525, "max_cluster_size": 1.39975, "peeled_edges": 1.19525}}
```
382 ns per shot, 473 under perf

| Phase | Share | ns per shot |
| --- | --- | --- |
| syndrome scan and setup | 44.5% | 170 |
| first round | 9.3% | 36 |
| forest and peeling | 8.8% | 33 |
| active cluster list | 7.7% | 29 |
| workspace reset | 7.4% | 28 |
| cluster merging | 6.6% | 25 |
| input check | 6.2% | 24 |
| in libc.so.6 | 3.9% | 15 |
| other | 3.7% | 14 |
| clearing the correction | 1.1% | 4 |
| growth loop | 0.5% | 2 |
| priority queue | 0.3% | 1 |
| edge growth | 0.1% | 0 |
| in ld-linux-x86-64.so.2 | 0.0% | 0 |

| Source line | Share | ns per shot |
| --- | --- | --- |
| qutric-decoder/src/workspace.rs:182 | 37.5% | 143 |
| qutric-decoder/src/decoder.rs:203 | 6.2% | 24 |
| qutric-decoder/src/workspace.rs:? | 4.5% | 17 |
| outside crates/ | 3.7% | 14 |
| qutric-decoder/src/workspace.rs:470 | 3.0% | 11 |
| qutric-decoder/src/disjoint_set.rs:24 | 2.1% | 8 |
| qutric-core/src/graph.rs:110 | 1.5% | 6 |
| qutric-decoder/src/disjoint_set.rs:23 | 1.4% | 5 |
| qutric-decoder/src/workspace.rs:270 | 1.3% | 5 |
| qutric-decoder/src/workspace.rs:271 | 1.2% | 5 |
| qutric-decoder/src/workspace.rs:187 | 1.0% | 4 |
| qutric-decoder/src/workspace.rs:275 | 1.0% | 4 |
| qutric-decoder/src/workspace.rs:514 | 1.0% | 4 |
| qutric-decoder/src/decoder.rs:107 | 0.9% | 3 |

## --distance 17 --probability 0.05 --growth weighted

```json
{"options": {"noise": "code_capacity", "distance": 17, "probability": 0.05, "growth": "weighted", "shots": 4000, "seconds": 5.0, "seed": 20261224}, "samples": 15652, "work_per_shot": {"defects": 99.6115, "odd_clusters": 99.6115, "final_clusters": 30.80275, "growth_iterations": 112.929, "half_edges_grown": 487.5905, "merges": 116.0735, "max_cluster_size": 27.09325, "peeled_edges": 116.0735}}
```
17171 ns per shot, 17884 under perf

| Phase | Share | ns per shot |
| --- | --- | --- |
| forest and peeling | 28.7% | 4925 |
| workspace reset | 16.0% | 2740 |
| cluster merging | 14.9% | 2564 |
| first round | 14.1% | 2421 |
| active cluster list | 10.5% | 1799 |
| syndrome scan and setup | 5.4% | 929 |
| edge growth | 4.4% | 750 |
| priority queue | 3.5% | 597 |
| growth loop | 1.5% | 251 |
| other | 0.4% | 69 |
| in libc.so.6 | 0.4% | 68 |
| input check | 0.3% | 48 |
| clearing the correction | 0.0% | 7 |
| in ld-linux-x86-64.so.2 | 0.0% | 1 |

| Source line | Share | ns per shot |
| --- | --- | --- |
| qutric-decoder/src/workspace.rs:470 | 6.0% | 1029 |
| outside crates/ | 5.6% | 964 |
| qutric-decoder/src/workspace.rs:? | 4.9% | 834 |
| qutric-decoder/src/disjoint_set.rs:27 | 3.5% | 607 |
| qutric-decoder/src/disjoint_set.rs:24 | 3.5% | 602 |
| qutric-decoder/src/workspace.rs:471 | 3.3% | 574 |
| qutric-decoder/src/workspace.rs:468 | 3.2% | 550 |
| qutric-decoder/src/disjoint_set.rs:28 | 2.6% | 443 |
| qutric-decoder/src/workspace.rs:273 | 2.4% | 404 |
| qutric-decoder/src/disjoint_set.rs:23 | 2.3% | 394 |
| qutric-core/src/graph.rs:103 | 2.3% | 389 |
| qutric-decoder/src/workspace.rs:271 | 2.0% | 343 |
| qutric-decoder/src/workspace.rs:532 | 2.0% | 337 |
| qutric-core/src/graph.rs:110 | 1.9% | 324 |

## --distance 17 --probability 0.05 --growth uniform

```json
{"options": {"noise": "code_capacity", "distance": 17, "probability": 0.05, "growth": "uniform", "shots": 4000, "seconds": 5.0, "seed": 20261224}, "samples": 14834, "work_per_shot": {"defects": 99.6115, "odd_clusters": 99.6115, "final_clusters": 30.83275, "growth_iterations": 4.6815, "half_edges_grown": 494.2415, "merges": 121.94775, "max_cluster_size": 29.93725, "peeled_edges": 121.94775}}
```
16551 ns per shot, 18205 under perf

| Phase | Share | ns per shot |
| --- | --- | --- |
| forest and peeling | 28.9% | 4790 |
| edge growth | 20.4% | 3369 |
| workspace reset | 16.7% | 2765 |
| cluster merging | 15.0% | 2486 |
| active cluster list | 11.3% | 1864 |
| syndrome scan and setup | 5.2% | 859 |
| growth loop | 1.4% | 233 |
| other | 0.5% | 78 |
| input check | 0.3% | 51 |
| in libc.so.6 | 0.3% | 46 |
| clearing the correction | 0.0% | 8 |
| in ld-linux-x86-64.so.2 | 0.0% | 2 |

| Source line | Share | ns per shot |
| --- | --- | --- |
| qutric-decoder/src/workspace.rs:? | 6.5% | 1074 |
| qutric-decoder/src/workspace.rs:470 | 6.1% | 1016 |
| outside crates/ | 3.9% | 652 |
| qutric-decoder/src/workspace.rs:468 | 3.4% | 561 |
| qutric-decoder/src/workspace.rs:471 | 3.2% | 530 |
| qutric-decoder/src/disjoint_set.rs:24 | 2.9% | 484 |
| qutric-decoder/src/workspace.rs:366 | 2.9% | 473 |
| qutric-decoder/src/disjoint_set.rs:27 | 2.8% | 457 |
| qutric-decoder/src/disjoint_set.rs:23 | 2.4% | 394 |
| qutric-decoder/src/disjoint_set.rs:28 | 2.2% | 370 |
| qutric-decoder/src/workspace.rs:360 | 2.2% | 366 |
| qutric-decoder/src/workspace.rs:532 | 2.2% | 365 |
| qutric-core/src/graph.rs:103 | 2.2% | 364 |
| qutric-decoder/src/workspace.rs:368 | 2.1% | 346 |

## --noise phenomenological --distance 13 --probability 0.01 --growth weighted

```json
{"options": {"noise": "phenomenological", "distance": 13, "probability": 0.01, "growth": "weighted", "shots": 4000, "seconds": 5.0, "seed": 20261224}, "samples": 14963, "work_per_shot": {"defects": 131.9105, "odd_clusters": 131.9105, "final_clusters": 52.1705, "growth_iterations": 138.0745, "half_edges_grown": 829.3555, "merges": 117.451, "max_cluster_size": 21.6895, "peeled_edges": 117.451}}
```
20383 ns per shot, 23197 under perf

| Phase | Share | ns per shot |
| --- | --- | --- |
| forest and peeling | 26.1% | 5323 |
| workspace reset | 18.6% | 3798 |
| first round | 18.2% | 3701 |
| cluster merging | 11.3% | 2301 |
| active cluster list | 9.9% | 2015 |
| syndrome scan and setup | 8.0% | 1625 |
| other | 2.0% | 403 |
| edge growth | 1.7% | 346 |
| in libc.so.6 | 1.5% | 304 |
| input check | 1.1% | 232 |
| priority queue | 1.1% | 226 |
| growth loop | 0.5% | 94 |
| clearing the correction | 0.1% | 11 |
| in ld-linux-x86-64.so.2 | 0.0% | 3 |

| Source line | Share | ns per shot |
| --- | --- | --- |
| qutric-decoder/src/workspace.rs:470 | 7.6% | 1546 |
| qutric-decoder/src/workspace.rs:? | 6.3% | 1276 |
| qutric-decoder/src/disjoint_set.rs:24 | 3.8% | 767 |
| qutric-decoder/src/disjoint_set.rs:27 | 3.3% | 681 |
| qutric-core/src/graph.rs:103 | 3.2% | 644 |
| outside crates/ | 3.2% | 643 |
| qutric-decoder/src/workspace.rs:271 | 3.1% | 642 |
| qutric-decoder/src/workspace.rs:182 | 3.0% | 614 |
| qutric-decoder/src/workspace.rs:532 | 3.0% | 603 |
| qutric-decoder/src/workspace.rs:471 | 2.9% | 584 |
| qutric-core/src/graph.rs:110 | 2.6% | 527 |
| qutric-decoder/src/workspace.rs:270 | 2.6% | 523 |
| qutric-decoder/src/workspace.rs:273 | 2.5% | 505 |
| qutric-decoder/src/disjoint_set.rs:28 | 2.2% | 455 |
