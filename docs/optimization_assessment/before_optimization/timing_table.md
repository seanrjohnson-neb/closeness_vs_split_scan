| method | GH55 | GH68 | GH54 | PL26 | GH45 | GH19 | GH51 |
|---|---|---|---|---|---|---|---|
| Closeness: Rust MS-BFS + reuse, 1 thread | 0.32 s | 0.89 s | 2.14 s | 2.16 s | 2.41 s | 1.23 min | 1.92 min |
| Closeness: Rust MS-BFS + reuse, 20 threads | 0.09 s | 0.29 s | 0.48 s | 0.54 s | 0.7 s | 14.8 s | 23.3 s |
| Closeness: Rust MS-BFS, 1 thread | 0.44 s | 0.98 s | 2.23 s | 2.18 s | 2.5 s | 1.29 min | 1.99 min |
| Closeness: Rust MS-BFS, 20 threads | 0.09 s | 0.25 s | 0.48 s | 0.52 s | 0.62 s | 15.4 s | 23.6 s |
| Closeness: networkx (Hornung & Terrapon) | 42.2 min | 55.3 min | 11.2 h | 11.3 h | 11.4 h | 7.82 d | 29.8 d |
| Closeness: scipy BFS | 2.95 min | 8.33 min | 27.8 min | 34.6 min | 23.2 min | 6.61 h | 19.6 h |
| Split events: domainator build_ssn (Python) | 1.4 s | 3.25 s | 3.55 s | 3.55 s | 6.62 s | 56.1 s | 1.29 min |
| Split events: domainator matrix_report (Python) | 1.18 s | 2.96 s | 3.29 s | 3.3 s | 6.45 s | 56.6 s | 1.33 min |
| Split events: domainatoredux build_ssn (Rust) | 0.06 s | 0.23 s | 0.29 s | 0.25 s | 0.65 s | 7.64 s | 9.17 s |
| Split events: domainatoredux matrix_report (Rust) | 0.15 s | 0.71 s | 0.8 s | 0.84 s | 1.82 s | 28.4 s | 45.3 s |
