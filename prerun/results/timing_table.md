| method | GH55 | GH68 | GH54 | PL26 | GH45 | GH19 | GH51 |
|---|---|---|---|---|---|---|---|
| Closeness: Rust MS-BFS + reuse, 1 thread | 0.32 s | 0.91 s | 2.09 s | 1.96 s | 2.54 s | 1.11 min | 1.81 min |
| Closeness: Rust MS-BFS + reuse, 20 threads | 0.1 s | 0.23 s | 0.48 s | 0.83 s | 0.58 s | 14.4 s | 22.3 s |
| Closeness: Rust MS-BFS, 1 thread | 0.39 s | 0.98 s | 2.11 s | 2.26 s | 2.44 s | 1.21 min | 1.92 min |
| Closeness: Rust MS-BFS, 20 threads | 0.07 s | 0.26 s | 0.46 s | 0.51 s | 0.61 s | 13.9 s | 22.7 s |
| Closeness: networkx (Hornung & Terrapon) | 36.3 min | 52.3 min | 10.8 h | 10.7 h | 11.2 h | 7.72 d | 28.2 d |
| Closeness: scipy BFS | 2.34 min | 6.83 min | 24.3 min | 30.5 min | 21.3 min | 6.29 h | 18.5 h |
| Split events: domainator build_ssn (Python), 1 thread | 1.2 s | 1.2 s | 1.24 s | 1.24 s | 1.85 s | 4.18 s | 5.33 s |
| Split events: domainator matrix_report (Python), 1 thread | 1.04 s | 1.12 s | 0.98 s | 0.97 s | 1.28 s | 3.87 s | 4.82 s |
| Split events: domainatoredux build_ssn (Rust), 1 thread | 0.04 s | 0.12 s | 0.14 s | 0.15 s | 0.34 s | 3.28 s | 4.51 s |
| Split events: domainatoredux build_ssn (Rust), 10 threads | 0.03 s | 0.07 s | 0.08 s | 0.08 s | 0.19 s | 1.39 s | 1.78 s |
| Split events: domainatoredux matrix_report (Rust), 1 thread | 0.03 s | 0.11 s | 0.13 s | 0.15 s | 0.34 s | 3.3 s | 4.57 s |
| Split events: domainatoredux matrix_report (Rust), 10 threads | 0.02 s | 0.07 s | 0.08 s | 0.08 s | 0.19 s | 1.39 s | 1.82 s |
