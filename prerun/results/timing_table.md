| method | GH55 | GH68 | GH54 | PL26 | GH45 | GH19 | GH51 |
|---|---|---|---|---|---|---|---|
| Closeness: Rust MS-BFS + reuse, 1 thread | 0.37 s | 0.88 s | 2.21 s | 2.2 s | 2.57 s | 1.16 min | 1.87 min |
| Closeness: Rust MS-BFS + reuse, 20 threads | 0.12 s | 0.28 s | 0.53 s | 0.82 s | 0.64 s | 14.9 s | 24.6 s |
| Closeness: Rust MS-BFS, 1 thread | 0.47 s | 1 s | 2.17 s | 2.25 s | 2.58 s | 1.28 min | 1.92 min |
| Closeness: Rust MS-BFS, 20 threads | 0.09 s | 0.27 s | 0.5 s | 0.53 s | 0.66 s | 15.4 s | 25.8 s |
| Closeness: networkx (Hornung & Terrapon) | 41.8 min | 57.1 min | 11.4 h | 10.9 h | 11.6 h | 7.57 d | 28.5 d |
| Closeness: scipy BFS | 2.63 min | 7.48 min | 26 min | 32.7 min | 22.2 min | 6.49 h | 19.3 h |
| Split events: domainator build_ssn (Python), 1 thread | 1.28 s | 1.3 s | 1.3 s | 1.28 s | 1.59 s | 4.42 s | 6.01 s |
| Split events: domainator matrix_report (Python), 1 thread | 0.89 s | 1.01 s | 1 s | 1 s | 1.29 s | 4.18 s | 5.63 s |
| Split events: domainatoredux build_ssn (Rust), 1 thread | 0.04 s | 0.13 s | 0.14 s | 0.15 s | 0.31 s | 3.4 s | 4.75 s |
| Split events: domainatoredux build_ssn (Rust), 10 threads | 0.03 s | 0.08 s | 0.09 s | 0.09 s | 0.19 s | 1.49 s | 2.04 s |
| Split events: domainatoredux matrix_report (Rust), 1 thread | 0.03 s | 0.12 s | 0.15 s | 0.14 s | 0.32 s | 3.45 s | 4.83 s |
| Split events: domainatoredux matrix_report (Rust), 10 threads | 0.02 s | 0.07 s | 0.08 s | 0.08 s | 0.18 s | 1.51 s | 2.29 s |
