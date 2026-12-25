# Results

Written by `report.py`. Do not edit.

0 of 8,467,000 corrections left a syndrome.

## Logical failures

Rates are percentages with 95% Clopper-Pearson intervals. The ratio divides a decoder's failure rate by that of QUTRIC's union-find on the same errors, so above 1 favors QUTRIC. **Bold** ratios have a 95% interval that excludes 1.

### perfect

| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 0.05 | QUTRIC union-find | 550 | 20,000 | 2.75 [2.53, 2.99] |  |
| 5 | 0.05 | Clustering, our code | 546 | 20,000 | 2.73 [2.51, 2.97] | 0.99 [0.95, 1.04] |
| 5 | 0.05 | Clustering, Bridgeman et al. | 1,606 | 20,000 | 8.03 [7.66, 8.42] | **2.92 [2.69, 3.17]** |
| 5 | 0.05 | Greedy fusion, ttc-simulator | 1,263 | 20,000 | 6.32 [5.98, 6.66] | **2.30 [2.12, 2.48]** |
| 5 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 299 | 20,000 | 1.5 [1.33, 1.67] | **0.54 [0.49, 0.60]** |
| 5 | 0.05 | BP+OSD, the same with order 0 | 300 | 20,000 | 1.5 [1.34, 1.68] | **0.55 [0.50, 0.60]** |
| 5 | 0.07 | QUTRIC union-find | 1,565 | 20,000 | 7.83 [7.46, 8.21] |  |
| 5 | 0.07 | Clustering, our code | 1,504 | 20,000 | 7.52 [7.16, 7.89] | **0.96 [0.94, 0.99]** |
| 5 | 0.07 | Clustering, Bridgeman et al. | 3,093 | 20,000 | 15.5 [15, 16] | **1.98 [1.88, 2.07]** |
| 5 | 0.07 | Greedy fusion, ttc-simulator | 2,758 | 20,000 | 13.8 [13.3, 14.3] | **1.76 [1.68, 1.84]** |
| 5 | 0.07 | BP+OSD, qutrit-depth5-qldpc | 907 | 20,000 | 4.54 [4.25, 4.83] | **0.58 [0.55, 0.61]** |
| 5 | 0.07 | BP+OSD, the same with order 0 | 910 | 20,000 | 4.55 [4.27, 4.85] | **0.58 [0.55, 0.61]** |
| 5 | 0.09 | QUTRIC union-find | 3,082 | 20,000 | 15.4 [14.9, 15.9] |  |
| 5 | 0.09 | Clustering, our code | 2,998 | 20,000 | 15 [14.5, 15.5] | **0.97 [0.96, 0.99]** |
| 5 | 0.09 | Clustering, Bridgeman et al. | 5,051 | 20,000 | 25.3 [24.7, 25.9] | **1.64 [1.59, 1.69]** |
| 5 | 0.09 | Greedy fusion, ttc-simulator | 4,755 | 20,000 | 23.8 [23.2, 24.4] | **1.54 [1.50, 1.59]** |
| 5 | 0.09 | BP+OSD, qutrit-depth5-qldpc | 1,948 | 20,000 | 9.74 [9.33, 10.2] | **0.63 [0.61, 0.65]** |
| 5 | 0.09 | BP+OSD, the same with order 0 | 1,964 | 20,000 | 9.82 [9.41, 10.2] | **0.64 [0.62, 0.66]** |
| 5 | 0.11 | QUTRIC union-find | 4,925 | 20,000 | 24.6 [24, 25.2] |  |
| 5 | 0.11 | Clustering, our code | 4,787 | 20,000 | 23.9 [23.3, 24.5] | **0.97 [0.96, 0.98]** |
| 5 | 0.11 | Clustering, Bridgeman et al. | 6,832 | 20,000 | 34.2 [33.5, 34.8] | **1.39 [1.35, 1.42]** |
| 5 | 0.11 | Greedy fusion, ttc-simulator | 6,788 | 20,000 | 33.9 [33.3, 34.6] | **1.38 [1.35, 1.41]** |
| 5 | 0.11 | BP+OSD, qutrit-depth5-qldpc | 3,347 | 20,000 | 16.7 [16.2, 17.3] | **0.68 [0.66, 0.70]** |
| 5 | 0.11 | BP+OSD, the same with order 0 | 3,383 | 20,000 | 16.9 [16.4, 17.4] | **0.69 [0.67, 0.70]** |
| 5 | 0.13 | QUTRIC union-find | 7,086 | 20,000 | 35.4 [34.8, 36.1] |  |
| 5 | 0.13 | Clustering, our code | 6,919 | 20,000 | 34.6 [33.9, 35.3] | **0.98 [0.97, 0.99]** |
| 5 | 0.13 | Clustering, Bridgeman et al. | 8,971 | 20,000 | 44.9 [44.2, 45.5] | **1.27 [1.24, 1.29]** |
| 5 | 0.13 | Greedy fusion, ttc-simulator | 8,829 | 20,000 | 44.1 [43.5, 44.8] | **1.25 [1.22, 1.27]** |
| 5 | 0.13 | BP+OSD, qutrit-depth5-qldpc | 5,198 | 20,000 | 26 [25.4, 26.6] | **0.73 [0.72, 0.75]** |
| 5 | 0.13 | BP+OSD, the same with order 0 | 5,276 | 20,000 | 26.4 [25.8, 27] | **0.74 [0.73, 0.76]** |
| 9 | 0.05 | QUTRIC union-find | 86 | 20,000 | 0.43 [0.344, 0.531] |  |
| 9 | 0.05 | Clustering, our code | 104 | 20,000 | 0.52 [0.425, 0.63] | **1.21 [1.00, 1.46]** |
| 9 | 0.05 | Clustering, Bridgeman et al. | 828 | 20,000 | 4.14 [3.87, 4.43] | **9.63 [7.78, 11.92]** |
| 9 | 0.05 | Greedy fusion, ttc-simulator | 626 | 20,000 | 3.13 [2.89, 3.38] | **7.28 [5.90, 8.99]** |
| 9 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 12 | 20,000 | 0.06 [0.031, 0.105] | **0.14 [0.08, 0.24]** |
| 9 | 0.05 | BP+OSD, the same with order 0 | 16 | 20,000 | 0.08 [0.0457, 0.13] | **0.19 [0.12, 0.30]** |
| 9 | 0.07 | QUTRIC union-find | 580 | 20,000 | 2.9 [2.67, 3.14] |  |
| 9 | 0.07 | Clustering, our code | 586 | 20,000 | 2.93 [2.7, 3.17] | 1.01 [0.95, 1.08] |
| 9 | 0.07 | Clustering, Bridgeman et al. | 2,292 | 20,000 | 11.5 [11, 11.9] | **3.95 [3.64, 4.29]** |
| 9 | 0.07 | Greedy fusion, ttc-simulator | 2,136 | 20,000 | 10.7 [10.3, 11.1] | **3.68 [3.40, 3.99]** |
| 9 | 0.07 | BP+OSD, qutrit-depth5-qldpc | 159 | 20,000 | 0.795 [0.677, 0.928] | **0.27 [0.24, 0.32]** |
| 9 | 0.07 | BP+OSD, the same with order 0 | 180 | 20,000 | 0.9 [0.774, 1.04] | **0.31 [0.27, 0.36]** |
| 9 | 0.09 | QUTRIC union-find | 1,953 | 20,000 | 9.77 [9.36, 10.2] |  |
| 9 | 0.09 | Clustering, our code | 1,974 | 20,000 | 9.87 [9.46, 10.3] | 1.01 [0.98, 1.04] |
| 9 | 0.09 | Clustering, Bridgeman et al. | 4,933 | 20,000 | 24.7 [24.1, 25.3] | **2.53 [2.42, 2.64]** |
| 9 | 0.09 | Greedy fusion, ttc-simulator | 4,743 | 20,000 | 23.7 [23.1, 24.3] | **2.43 [2.33, 2.53]** |
| 9 | 0.09 | BP+OSD, qutrit-depth5-qldpc | 635 | 20,000 | 3.17 [2.94, 3.43] | **0.33 [0.30, 0.35]** |
| 9 | 0.09 | BP+OSD, the same with order 0 | 731 | 20,000 | 3.65 [3.4, 3.92] | **0.37 [0.35, 0.40]** |
| 9 | 0.11 | QUTRIC union-find | 4,397 | 20,000 | 22 [21.4, 22.6] |  |
| 9 | 0.11 | Clustering, our code | 4,340 | 20,000 | 21.7 [21.1, 22.3] | 0.99 [0.97, 1.01] |
| 9 | 0.11 | Clustering, Bridgeman et al. | 7,807 | 20,000 | 39 [38.4, 39.7] | **1.78 [1.73, 1.83]** |
| 9 | 0.11 | Greedy fusion, ttc-simulator | 7,895 | 20,000 | 39.5 [38.8, 40.2] | **1.80 [1.75, 1.84]** |
| 9 | 0.11 | BP+OSD, qutrit-depth5-qldpc | 1,952 | 20,000 | 9.76 [9.35, 10.2] | **0.44 [0.43, 0.46]** |
| 9 | 0.11 | BP+OSD, the same with order 0 | 2,199 | 20,000 | 11 [10.6, 11.4] | **0.50 [0.48, 0.52]** |
| 9 | 0.13 | QUTRIC union-find | 7,479 | 20,000 | 37.4 [36.7, 38.1] |  |
| 9 | 0.13 | Clustering, our code | 7,299 | 20,000 | 36.5 [35.8, 37.2] | **0.98 [0.96, 0.99]** |
| 9 | 0.13 | Clustering, Bridgeman et al. | 10,668 | 20,000 | 53.3 [52.6, 54] | **1.43 [1.40, 1.45]** |
| 9 | 0.13 | Greedy fusion, ttc-simulator | 10,809 | 20,000 | 54 [53.4, 54.7] | **1.45 [1.42, 1.47]** |
| 9 | 0.13 | BP+OSD, qutrit-depth5-qldpc | 4,136 | 20,000 | 20.7 [20.1, 21.2] | **0.55 [0.54, 0.57]** |
| 9 | 0.13 | BP+OSD, the same with order 0 | 4,598 | 20,000 | 23 [22.4, 23.6] | **0.61 [0.60, 0.63]** |
| 13 | 0.05 | QUTRIC union-find | 9 | 20,000 | 0.045 [0.0206, 0.0854] |  |
| 13 | 0.05 | Clustering, our code | 28 | 20,000 | 0.14 [0.093, 0.202] | **3.11 [1.64, 5.91]** |
| 13 | 0.05 | Clustering, Bridgeman et al. | 399 | 20,000 | 2 [1.81, 2.2] | **44.33 [23.05, 85.28]** |
| 13 | 0.05 | Greedy fusion, ttc-simulator | 389 | 20,000 | 1.95 [1.76, 2.15] | **43.22 [22.51, 83.00]** |
| 13 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 1 | 20,000 | 0.005 [0.000127, 0.0279] | **0.11 [0.01, 0.88]** |
| 13 | 0.05 | BP+OSD, the same with order 0 | 1 | 20,000 | 0.005 [0.000127, 0.0279] | **0.11 [0.01, 0.88]** |
| 13 | 0.07 | QUTRIC union-find | 217 | 20,000 | 1.08 [0.946, 1.24] |  |
| 13 | 0.07 | Clustering, our code | 327 | 20,000 | 1.64 [1.46, 1.82] | **1.51 [1.32, 1.71]** |
| 13 | 0.07 | Clustering, Bridgeman et al. | 1,838 | 20,000 | 9.19 [8.79, 9.6] | **8.47 [7.40, 9.70]** |
| 13 | 0.07 | Greedy fusion, ttc-simulator | 1,768 | 20,000 | 8.84 [8.45, 9.24] | **8.15 [7.13, 9.30]** |
| 13 | 0.07 | BP+OSD, qutrit-depth5-qldpc | 34 | 20,000 | 0.17 [0.118, 0.237] | **0.16 [0.11, 0.22]** |
| 13 | 0.07 | BP+OSD, the same with order 0 | 44 | 20,000 | 0.22 [0.16, 0.295] | **0.20 [0.15, 0.27]** |
| 13 | 0.09 | QUTRIC union-find | 1,234 | 20,000 | 6.17 [5.84, 6.51] |  |
| 13 | 0.09 | Clustering, our code | 1,455 | 20,000 | 7.28 [6.92, 7.64] | **1.18 [1.12, 1.24]** |
| 13 | 0.09 | Clustering, Bridgeman et al. | 4,725 | 20,000 | 23.6 [23, 24.2] | **3.83 [3.62, 4.05]** |
| 13 | 0.09 | Greedy fusion, ttc-simulator | 4,751 | 20,000 | 23.8 [23.2, 24.4] | **3.85 [3.65, 4.06]** |
| 13 | 0.09 | BP+OSD, qutrit-depth5-qldpc | 252 | 20,000 | 1.26 [1.11, 1.42] | **0.20 [0.18, 0.23]** |
| 13 | 0.09 | BP+OSD, the same with order 0 | 315 | 20,000 | 1.57 [1.41, 1.76] | **0.26 [0.23, 0.28]** |
| 13 | 0.11 | QUTRIC union-find | 4,002 | 20,000 | 20 [19.5, 20.6] |  |
| 13 | 0.11 | Clustering, our code | 4,244 | 20,000 | 21.2 [20.7, 21.8] | **1.06 [1.03, 1.09]** |
| 13 | 0.11 | Clustering, Bridgeman et al. | 8,648 | 20,000 | 43.2 [42.6, 43.9] | **2.16 [2.10, 2.23]** |
| 13 | 0.11 | Greedy fusion, ttc-simulator | 8,779 | 20,000 | 43.9 [43.2, 44.6] | **2.19 [2.13, 2.26]** |
| 13 | 0.11 | BP+OSD, qutrit-depth5-qldpc | 1,317 | 20,000 | 6.58 [6.25, 6.94] | **0.33 [0.31, 0.35]** |
| 13 | 0.11 | BP+OSD, the same with order 0 | 1,517 | 20,000 | 7.58 [7.22, 7.96] | **0.38 [0.36, 0.40]** |
| 13 | 0.13 | QUTRIC union-find | 7,955 | 20,000 | 39.8 [39.1, 40.5] |  |
| 13 | 0.13 | Clustering, our code | 8,100 | 20,000 | 40.5 [39.8, 41.2] | **1.02 [1.00, 1.03]** |
| 13 | 0.13 | Clustering, Bridgeman et al. | 12,225 | 20,000 | 61.1 [60.4, 61.8] | **1.54 [1.51, 1.57]** |
| 13 | 0.13 | Greedy fusion, ttc-simulator | 12,473 | 20,000 | 62.4 [61.7, 63] | **1.57 [1.54, 1.60]** |
| 13 | 0.13 | BP+OSD, qutrit-depth5-qldpc | 3,961 | 20,000 | 19.8 [19.3, 20.4] | **0.50 [0.49, 0.51]** |
| 13 | 0.13 | BP+OSD, the same with order 0 | 4,401 | 20,000 | 22 [21.4, 22.6] | **0.55 [0.54, 0.57]** |
| 17 | 0.05 | QUTRIC union-find | 3 | 20,000 | 0.015 [0.00309, 0.0438] |  |
| 17 | 0.05 | Clustering, our code | 12 | 20,000 | 0.06 [0.031, 0.105] | **4.00 [1.35, 11.82]** |
| 17 | 0.05 | Clustering, Bridgeman et al. | 279 | 20,000 | 1.4 [1.24, 1.57] | **93.00 [30.18, 286.61]** |
| 17 | 0.05 | Greedy fusion, ttc-simulator | 200 | 20,000 | 1 [0.867, 1.15] | **66.67 [21.68, 204.96]** |
| 17 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 1 | 20,000 | 0.005 [0.000127, 0.0279] | 0.33 [0.07, 1.65] |
| 17 | 0.05 | BP+OSD, the same with order 0 | 1 | 20,000 | 0.005 [0.000127, 0.0279] | 0.33 [0.07, 1.65] |
| 17 | 0.07 | QUTRIC union-find | 87 | 20,000 | 0.435 [0.349, 0.536] |  |
| 17 | 0.07 | Clustering, our code | 174 | 20,000 | 0.87 [0.746, 1.01] | **2.00 [1.61, 2.48]** |
| 17 | 0.07 | Clustering, Bridgeman et al. | 1,568 | 20,000 | 7.84 [7.47, 8.22] | **18.02 [14.58, 22.27]** |
| 17 | 0.07 | Greedy fusion, ttc-simulator | 1,477 | 20,000 | 7.38 [7.03, 7.76] | **16.98 [13.76, 20.95]** |
| 17 | 0.07 | BP+OSD, qutrit-depth5-qldpc | 15 | 20,000 | 0.075 [0.042, 0.124] | **0.17 [0.10, 0.29]** |
| 17 | 0.07 | BP+OSD, the same with order 0 | 16 | 20,000 | 0.08 [0.0457, 0.13] | **0.18 [0.11, 0.30]** |
| 17 | 0.09 | QUTRIC union-find | 805 | 20,000 | 4.03 [3.76, 4.31] |  |
| 17 | 0.09 | Clustering, our code | 1,143 | 20,000 | 5.71 [5.4, 6.05] | **1.42 [1.33, 1.52]** |
| 17 | 0.09 | Clustering, Bridgeman et al. | 4,693 | 20,000 | 23.5 [22.9, 24.1] | **5.83 [5.44, 6.25]** |
| 17 | 0.09 | Greedy fusion, ttc-simulator | 4,730 | 20,000 | 23.6 [23.1, 24.2] | **5.88 [5.49, 6.29]** |
| 17 | 0.09 | BP+OSD, qutrit-depth5-qldpc | 147 | 20,000 | 0.735 [0.621, 0.863] | **0.18 [0.16, 0.21]** |
| 17 | 0.09 | BP+OSD, the same with order 0 | 161 | 20,000 | 0.805 [0.686, 0.939] | **0.20 [0.17, 0.23]** |
| 17 | 0.11 | QUTRIC union-find | 3,487 | 20,000 | 17.4 [16.9, 18] |  |
| 17 | 0.11 | Clustering, our code | 4,021 | 20,000 | 20.1 [19.6, 20.7] | **1.15 [1.12, 1.19]** |
| 17 | 0.11 | Clustering, Bridgeman et al. | 9,384 | 20,000 | 46.9 [46.2, 47.6] | **2.69 [2.61, 2.78]** |
| 17 | 0.11 | Greedy fusion, ttc-simulator | 9,483 | 20,000 | 47.4 [46.7, 48.1] | **2.72 [2.64, 2.80]** |
| 17 | 0.11 | BP+OSD, qutrit-depth5-qldpc | 1,158 | 20,000 | 5.79 [5.47, 6.12] | **0.33 [0.31, 0.35]** |
| 17 | 0.11 | BP+OSD, the same with order 0 | 1,219 | 20,000 | 6.09 [5.77, 6.44] | **0.35 [0.33, 0.37]** |
| 17 | 0.13 | QUTRIC union-find | 8,339 | 20,000 | 41.7 [41, 42.4] |  |
| 17 | 0.13 | Clustering, our code | 8,772 | 20,000 | 43.9 [43.2, 44.6] | **1.05 [1.04, 1.07]** |
| 17 | 0.13 | Clustering, Bridgeman et al. | 13,422 | 20,000 | 67.1 [66.5, 67.8] | **1.61 [1.58, 1.64]** |
| 17 | 0.13 | Greedy fusion, ttc-simulator | 13,668 | 20,000 | 68.3 [67.7, 69] | **1.64 [1.61, 1.67]** |
| 17 | 0.13 | BP+OSD, qutrit-depth5-qldpc | 4,110 | 20,000 | 20.6 [20, 21.1] | **0.49 [0.48, 0.51]** |
| 17 | 0.13 | BP+OSD, the same with order 0 | 4,211 | 20,000 | 21.1 [20.5, 21.6] | **0.50 [0.49, 0.52]** |
| 25 | 0.05 | QUTRIC union-find | 0 | 20,000 | 0 [0, 0.0184] |  |
| 25 | 0.05 | Clustering, our code | 2 | 20,000 | 0.01 [0.00121, 0.0361] | too few failures |
| 25 | 0.05 | Clustering, Bridgeman et al. | 88 | 20,000 | 0.44 [0.353, 0.542] | too few failures |
| 25 | 0.05 | Greedy fusion, ttc-simulator | 74 | 20,000 | 0.37 [0.291, 0.464] | too few failures |
| 25 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 0 | 20,000 | 0 [0, 0.0184] | too few failures |
| 25 | 0.05 | BP+OSD, the same with order 0 | 0 | 20,000 | 0 [0, 0.0184] | too few failures |
| 25 | 0.07 | QUTRIC union-find | 13 | 20,000 | 0.065 [0.0346, 0.111] |  |
| 25 | 0.07 | Clustering, our code | 50 | 20,000 | 0.25 [0.186, 0.329] | **3.85 [2.20, 6.73]** |
| 25 | 0.07 | Clustering, Bridgeman et al. | 1,084 | 20,000 | 5.42 [5.11, 5.74] | **83.38 [48.36, 143.79]** |
| 25 | 0.07 | Greedy fusion, ttc-simulator | 1,030 | 20,000 | 5.15 [4.85, 5.47] | **79.23 [45.94, 136.63]** |
| 25 | 0.07 | BP+OSD, qutrit-depth5-qldpc | 3 | 20,000 | 0.015 [0.00309, 0.0438] | **0.23 [0.07, 0.75]** |
| 25 | 0.07 | BP+OSD, the same with order 0 | 3 | 20,000 | 0.015 [0.00309, 0.0438] | **0.23 [0.07, 0.75]** |
| 25 | 0.09 | QUTRIC union-find | 328 | 20,000 | 1.64 [1.47, 1.83] |  |
| 25 | 0.09 | Clustering, our code | 737 | 20,000 | 3.69 [3.43, 3.96] | **2.25 [2.02, 2.50]** |
| 25 | 0.09 | Clustering, Bridgeman et al. | 4,871 | 20,000 | 24.4 [23.8, 25] | **14.85 [13.32, 16.55]** |
| 25 | 0.09 | Greedy fusion, ttc-simulator | 5,036 | 20,000 | 25.2 [24.6, 25.8] | **15.35 [13.79, 17.10]** |
| 25 | 0.09 | BP+OSD, qutrit-depth5-qldpc | 66 | 20,000 | 0.33 [0.255, 0.42] | **0.20 [0.16, 0.26]** |
| 25 | 0.09 | BP+OSD, the same with order 0 | 66 | 20,000 | 0.33 [0.255, 0.42] | **0.20 [0.16, 0.26]** |
| 25 | 0.11 | QUTRIC union-find | 2,879 | 20,000 | 14.4 [13.9, 14.9] |  |
| 25 | 0.11 | Clustering, our code | 4,027 | 20,000 | 20.1 [19.6, 20.7] | **1.40 [1.35, 1.45]** |
| 25 | 0.11 | Clustering, Bridgeman et al. | 10,690 | 20,000 | 53.5 [52.8, 54.1] | **3.71 [3.59, 3.84]** |
| 25 | 0.11 | Greedy fusion, ttc-simulator | 10,923 | 20,000 | 54.6 [53.9, 55.3] | **3.79 [3.67, 3.93]** |
| 25 | 0.11 | BP+OSD, qutrit-depth5-qldpc | 827 | 20,000 | 4.13 [3.86, 4.42] | **0.29 [0.27, 0.31]** |
| 25 | 0.11 | BP+OSD, the same with order 0 | 827 | 20,000 | 4.13 [3.86, 4.42] | **0.29 [0.27, 0.31]** |
| 25 | 0.13 | QUTRIC union-find | 9,110 | 20,000 | 45.5 [44.9, 46.2] |  |
| 25 | 0.13 | Clustering, our code | 10,018 | 20,000 | 50.1 [49.4, 50.8] | **1.10 [1.08, 1.12]** |
| 25 | 0.13 | Clustering, Bridgeman et al. | 15,126 | 20,000 | 75.6 [75, 76.2] | **1.66 [1.63, 1.69]** |
| 25 | 0.13 | Greedy fusion, ttc-simulator | 15,442 | 20,000 | 77.2 [76.6, 77.8] | **1.70 [1.67, 1.72]** |
| 25 | 0.13 | BP+OSD, qutrit-depth5-qldpc | 4,287 | 20,000 | 21.4 [20.9, 22] | **0.47 [0.46, 0.48]** |
| 25 | 0.13 | BP+OSD, the same with order 0 | 4,287 | 20,000 | 21.4 [20.9, 22] | **0.47 [0.46, 0.48]** |

### perfect-slow

| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 0.05 | QUTRIC union-find | 138 | 5,000 | 2.76 [2.32, 3.25] |  |
| 5 | 0.05 | Union-find, qLDPC | 171 | 5,000 | 3.42 [2.93, 3.96] | **1.24 [1.08, 1.42]** |
| 5 | 0.05 | Renormalization, QTop | 315 | 5,000 | 6.3 [5.64, 7.01] | **2.28 [1.95, 2.67]** |
| 5 | 0.07 | QUTRIC union-find | 390 | 5,000 | 7.8 [7.07, 8.58] |  |
| 5 | 0.07 | Union-find, qLDPC | 444 | 5,000 | 8.88 [8.11, 9.7] | **1.14 [1.06, 1.23]** |
| 5 | 0.07 | Renormalization, QTop | 684 | 5,000 | 13.7 [12.7, 14.7] | **1.75 [1.60, 1.92]** |
| 5 | 0.09 | QUTRIC union-find | 787 | 5,000 | 15.7 [14.7, 16.8] |  |
| 5 | 0.09 | Union-find, qLDPC | 851 | 5,000 | 17 [16, 18.1] | **1.08 [1.03, 1.14]** |
| 5 | 0.09 | Renormalization, QTop | 1,253 | 5,000 | 25.1 [23.9, 26.3] | **1.59 [1.50, 1.69]** |
| 5 | 0.11 | QUTRIC union-find | 1,128 | 5,000 | 22.6 [21.4, 23.7] |  |
| 5 | 0.11 | Union-find, qLDPC | 1,302 | 5,000 | 26 [24.8, 27.3] | **1.15 [1.11, 1.20]** |
| 5 | 0.11 | Renormalization, QTop | 1,732 | 5,000 | 34.6 [33.3, 36] | **1.54 [1.46, 1.61]** |
| 5 | 0.13 | QUTRIC union-find | 1,807 | 5,000 | 36.1 [34.8, 37.5] |  |
| 5 | 0.13 | Union-find, qLDPC | 1,876 | 5,000 | 37.5 [36.2, 38.9] | **1.04 [1.01, 1.07]** |
| 5 | 0.13 | Renormalization, QTop | 2,326 | 5,000 | 46.5 [45.1, 47.9] | **1.29 [1.24, 1.34]** |
| 9 | 0.05 | QUTRIC union-find | 21 | 5,000 | 0.42 [0.26, 0.641] |  |
| 9 | 0.05 | Union-find, qLDPC | 123 | 5,000 | 2.46 [2.05, 2.93] | **5.86 [3.88, 8.84]** |
| 9 | 0.05 | Renormalization, QTop | 136 | 5,000 | 2.72 [2.29, 3.21] | **6.48 [4.26, 9.85]** |
| 9 | 0.07 | QUTRIC union-find | 134 | 5,000 | 2.68 [2.25, 3.17] |  |
| 9 | 0.07 | Union-find, qLDPC | 572 | 5,000 | 11.4 [10.6, 12.4] | **4.27 [3.63, 5.02]** |
| 9 | 0.07 | Renormalization, QTop | 506 | 5,000 | 10.1 [9.3, 11] | **3.78 [3.21, 4.45]** |
| 9 | 0.09 | QUTRIC union-find | 510 | 5,000 | 10.2 [9.37, 11.1] |  |
| 9 | 0.09 | Union-find, qLDPC | 1,307 | 5,000 | 26.1 [24.9, 27.4] | **2.56 [2.37, 2.77]** |
| 9 | 0.09 | Renormalization, QTop | 1,165 | 5,000 | 23.3 [22.1, 24.5] | **2.28 [2.11, 2.47]** |
| 9 | 0.11 | QUTRIC union-find | 1,033 | 5,000 | 20.7 [19.5, 21.8] |  |
| 9 | 0.11 | Union-find, qLDPC | 2,148 | 5,000 | 43 [41.6, 44.3] | **2.08 [1.97, 2.19]** |
| 9 | 0.11 | Renormalization, QTop | 1,994 | 5,000 | 39.9 [38.5, 41.3] | **1.93 [1.83, 2.03]** |
| 9 | 0.13 | QUTRIC union-find | 1,855 | 5,000 | 37.1 [35.8, 38.5] |  |
| 9 | 0.13 | Union-find, qLDPC | 2,917 | 5,000 | 58.3 [57, 59.7] | **1.57 [1.52, 1.63]** |
| 9 | 0.13 | Renormalization, QTop | 2,847 | 5,000 | 56.9 [55.6, 58.3] | **1.53 [1.48, 1.59]** |
| 13 | 0.05 | QUTRIC union-find | 2 | 5,000 | 0.04 [0.00484, 0.144] |  |
| 13 | 0.05 | Union-find, qLDPC | 115 | 5,000 | 2.3 [1.9, 2.75] | **57.50 [14.56, 227.15]** |
| 13 | 0.05 | Renormalization, QTop | 43 | 5,000 | 0.86 [0.623, 1.16] | **21.50 [5.21, 88.75]** |
| 13 | 0.07 | QUTRIC union-find | 49 | 5,000 | 0.98 [0.726, 1.29] |  |
| 13 | 0.07 | Union-find, qLDPC | 656 | 5,000 | 13.1 [12.2, 14.1] | **13.39 [10.15, 17.66]** |
| 13 | 0.07 | Renormalization, QTop | 301 | 5,000 | 6.02 [5.38, 6.72] | **6.14 [4.67, 8.09]** |
| 13 | 0.09 | QUTRIC union-find | 311 | 5,000 | 6.22 [5.57, 6.93] |  |
| 13 | 0.09 | Union-find, qLDPC | 1,691 | 5,000 | 33.8 [32.5, 35.2] | **5.44 [4.89, 6.05]** |
| 13 | 0.09 | Renormalization, QTop | 1,040 | 5,000 | 20.8 [19.7, 22] | **3.34 [3.01, 3.71]** |
| 13 | 0.11 | QUTRIC union-find | 1,002 | 5,000 | 20 [18.9, 21.2] |  |
| 13 | 0.11 | Union-find, qLDPC | 2,871 | 5,000 | 57.4 [56, 58.8] | **2.87 [2.71, 3.03]** |
| 13 | 0.11 | Renormalization, QTop | 2,189 | 5,000 | 43.8 [42.4, 45.2] | **2.18 [2.07, 2.31]** |
| 13 | 0.13 | QUTRIC union-find | 1,997 | 5,000 | 39.9 [38.6, 41.3] |  |
| 13 | 0.13 | Union-find, qLDPC | 3,594 | 5,000 | 71.9 [70.6, 73.1] | **1.80 [1.74, 1.86]** |
| 13 | 0.13 | Renormalization, QTop | 3,208 | 5,000 | 64.2 [62.8, 65.5] | **1.61 [1.55, 1.66]** |

### perfect-exact

| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 0.05 | QUTRIC union-find | 138 | 5,000 | 2.76 [2.32, 3.25] |  |
| 5 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 77 | 5,000 | 1.54 [1.22, 1.92] | **0.56 [0.46, 0.68]** |
| 5 | 0.05 | Integer program, qLDPC | 79 | 5,000 | 1.58 [1.25, 1.97] | **0.57 [0.47, 0.70]** |
| 5 | 0.08 | QUTRIC union-find | 558 | 5,000 | 11.2 [10.3, 12.1] |  |
| 5 | 0.08 | BP+OSD, qutrit-depth5-qldpc | 319 | 5,000 | 6.38 [5.72, 7.09] | **0.57 [0.52, 0.63]** |
| 5 | 0.08 | Integer program, qLDPC | 328 | 5,000 | 6.56 [5.89, 7.28] | **0.59 [0.54, 0.64]** |
| 5 | 0.11 | QUTRIC union-find | 1,128 | 5,000 | 22.6 [21.4, 23.7] |  |
| 5 | 0.11 | BP+OSD, qutrit-depth5-qldpc | 755 | 5,000 | 15.1 [14.1, 16.1] | **0.67 [0.63, 0.71]** |
| 5 | 0.11 | Integer program, qLDPC | 795 | 5,000 | 15.9 [14.9, 16.9] | **0.70 [0.67, 0.74]** |
| 9 | 0.05 | QUTRIC union-find | 21 | 5,000 | 0.42 [0.26, 0.641] |  |
| 9 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 5 | 5,000 | 0.1 [0.0325, 0.233] | **0.24 [0.11, 0.54]** |
| 9 | 0.05 | Integer program, qLDPC | 4 | 5,000 | 0.08 [0.0218, 0.205] | **0.19 [0.07, 0.48]** |
| 9 | 0.08 | QUTRIC union-find | 262 | 5,000 | 5.24 [4.64, 5.89] |  |
| 9 | 0.08 | BP+OSD, qutrit-depth5-qldpc | 73 | 5,000 | 1.46 [1.15, 1.83] | **0.28 [0.23, 0.34]** |
| 9 | 0.08 | Integer program, qLDPC | 85 | 5,000 | 1.7 [1.36, 2.1] | **0.32 [0.27, 0.40]** |
| 9 | 0.11 | QUTRIC union-find | 1,033 | 5,000 | 20.7 [19.5, 21.8] |  |
| 9 | 0.11 | BP+OSD, qutrit-depth5-qldpc | 463 | 5,000 | 9.26 [8.47, 10.1] | **0.45 [0.41, 0.49]** |
| 9 | 0.11 | Integer program, qLDPC | 445 | 5,000 | 8.9 [8.12, 9.72] | **0.43 [0.40, 0.47]** |

### perfect-exact-small

| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 0.05 | QUTRIC union-find | 65 | 2,000 | 3.25 [2.52, 4.12] |  |
| 5 | 0.05 | Integer program, qLDPC | 36 | 2,000 | 1.8 [1.26, 2.48] | **0.55 [0.41, 0.76]** |
| 5 | 0.05 | Integer program, Spencer et al. | 32 | 2,000 | 1.6 [1.1, 2.25] | **0.49 [0.36, 0.68]** |
| 5 | 0.08 | QUTRIC union-find | 227 | 2,000 | 11.3 [9.99, 12.8] |  |
| 5 | 0.08 | Integer program, qLDPC | 137 | 2,000 | 6.85 [5.78, 8.05] | **0.60 [0.52, 0.70]** |
| 5 | 0.08 | Integer program, Spencer et al. | 137 | 2,000 | 6.85 [5.78, 8.05] | **0.60 [0.52, 0.69]** |
| 5 | 0.11 | QUTRIC union-find | 460 | 2,000 | 23 [21.2, 24.9] |  |
| 5 | 0.11 | Integer program, qLDPC | 323 | 2,000 | 16.1 [14.6, 17.8] | **0.70 [0.64, 0.76]** |
| 5 | 0.11 | Integer program, Spencer et al. | 307 | 2,000 | 15.3 [13.8, 17] | **0.67 [0.61, 0.73]** |

### perfect-low

| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 0.03 | QUTRIC union-find | 2,310 | 400,000 | 0.578 [0.554, 0.601] |  |
| 5 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 1,035 | 400,000 | 0.259 [0.243, 0.275] | **0.45 [0.42, 0.47]** |
| 5 | 0.05 | QUTRIC union-find | 11,394 | 400,000 | 2.85 [2.8, 2.9] |  |
| 5 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 5,842 | 400,000 | 1.46 [1.42, 1.5] | **0.51 [0.50, 0.52]** |
| 9 | 0.03 | QUTRIC union-find | 116 | 400,000 | 0.029 [0.024, 0.0348] |  |
| 9 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 23 | 400,000 | 0.00575 [0.00365, 0.00863] | **0.20 [0.13, 0.29]** |
| 9 | 0.05 | QUTRIC union-find | 1,870 | 400,000 | 0.468 [0.447, 0.489] |  |
| 9 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 408 | 400,000 | 0.102 [0.0923, 0.112] | **0.22 [0.20, 0.24]** |
| 13 | 0.03 | QUTRIC union-find | 1 | 400,000 | 0.00025 [6.33e-06, 0.00139] |  |
| 13 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 0 | 400,000 | 0 [0, 0.000922] | too few failures |
| 13 | 0.05 | QUTRIC union-find | 301 | 400,000 | 0.0752 [0.067, 0.0842] |  |
| 13 | 0.05 | BP+OSD, qutrit-depth5-qldpc | 32 | 400,000 | 0.008 [0.00547, 0.0113] | **0.11 [0.08, 0.15]** |

### noisy

| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | 0.01 | QUTRIC union-find | 73 | 5,000 | 1.46 [1.15, 1.83] |  |
| 3 | 0.01 | Clustering, our code | 75 | 5,000 | 1.5 [1.18, 1.88] | 1.03 [0.86, 1.23] |
| 3 | 0.01 | Clustering, Bridgeman et al. | 99 | 5,000 | 1.98 [1.61, 2.41] | **1.36 [1.11, 1.66]** |
| 3 | 0.01 | Union-find, qLDPC | 78 | 5,000 | 1.56 [1.24, 1.94] | 1.07 [0.93, 1.22] |
| 3 | 0.01 | BP+OSD, qutrit-depth5-qldpc | 36 | 5,000 | 0.72 [0.505, 0.995] | **0.49 [0.37, 0.66]** |
| 3 | 0.01 | BP+OSD, the same with order 0 | 36 | 5,000 | 0.72 [0.505, 0.995] | **0.49 [0.37, 0.66]** |
| 3 | 0.02 | QUTRIC union-find | 296 | 5,000 | 5.92 [5.28, 6.61] |  |
| 3 | 0.02 | Clustering, our code | 293 | 5,000 | 5.86 [5.22, 6.55] | 0.99 [0.92, 1.07] |
| 3 | 0.02 | Clustering, Bridgeman et al. | 382 | 5,000 | 7.64 [6.92, 8.41] | **1.29 [1.17, 1.43]** |
| 3 | 0.02 | Union-find, qLDPC | 363 | 5,000 | 7.26 [6.56, 8.01] | **1.23 [1.14, 1.31]** |
| 3 | 0.02 | BP+OSD, qutrit-depth5-qldpc | 137 | 5,000 | 2.74 [2.31, 3.23] | **0.46 [0.40, 0.53]** |
| 3 | 0.02 | BP+OSD, the same with order 0 | 137 | 5,000 | 2.74 [2.31, 3.23] | **0.46 [0.40, 0.53]** |
| 3 | 0.03 | QUTRIC union-find | 634 | 5,000 | 12.7 [11.8, 13.6] |  |
| 3 | 0.03 | Clustering, our code | 626 | 5,000 | 12.5 [11.6, 13.5] | 0.99 [0.95, 1.03] |
| 3 | 0.03 | Clustering, Bridgeman et al. | 733 | 5,000 | 14.7 [13.7, 15.7] | **1.16 [1.08, 1.24]** |
| 3 | 0.03 | Union-find, qLDPC | 750 | 5,000 | 15 [14, 16] | **1.18 [1.13, 1.24]** |
| 3 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 351 | 5,000 | 7.02 [6.33, 7.76] | **0.55 [0.51, 0.60]** |
| 3 | 0.03 | BP+OSD, the same with order 0 | 352 | 5,000 | 7.04 [6.35, 7.78] | **0.56 [0.51, 0.60]** |
| 5 | 0.01 | QUTRIC union-find | 15 | 5,000 | 0.3 [0.168, 0.494] |  |
| 5 | 0.01 | Clustering, our code | 15 | 5,000 | 0.3 [0.168, 0.494] | 1.00 [0.77, 1.30] |
| 5 | 0.01 | Clustering, Bridgeman et al. | 112 | 5,000 | 2.24 [1.85, 2.69] | **7.47 [4.51, 12.36]** |
| 5 | 0.01 | Union-find, qLDPC | 38 | 5,000 | 0.76 [0.538, 1.04] | **2.53 [1.68, 3.82]** |
| 5 | 0.01 | BP+OSD, qutrit-depth5-qldpc | 4 | 5,000 | 0.08 [0.0218, 0.205] | **0.27 [0.11, 0.66]** |
| 5 | 0.01 | BP+OSD, the same with order 0 | 4 | 5,000 | 0.08 [0.0218, 0.205] | **0.27 [0.11, 0.66]** |
| 5 | 0.02 | QUTRIC union-find | 125 | 5,000 | 2.5 [2.09, 2.97] |  |
| 5 | 0.02 | Clustering, our code | 120 | 5,000 | 2.4 [1.99, 2.86] | 0.96 [0.86, 1.07] |
| 5 | 0.02 | Clustering, Bridgeman et al. | 554 | 5,000 | 11.1 [10.2, 12] | **4.43 [3.72, 5.28]** |
| 5 | 0.02 | Union-find, qLDPC | 454 | 5,000 | 9.08 [8.3, 9.91] | **3.63 [3.10, 4.26]** |
| 5 | 0.02 | BP+OSD, qutrit-depth5-qldpc | 33 | 5,000 | 0.66 [0.455, 0.926] | **0.26 [0.19, 0.36]** |
| 5 | 0.02 | BP+OSD, the same with order 0 | 34 | 5,000 | 0.68 [0.471, 0.949] | **0.27 [0.20, 0.37]** |
| 5 | 0.03 | QUTRIC union-find | 487 | 5,000 | 9.74 [8.93, 10.6] |  |
| 5 | 0.03 | Clustering, our code | 495 | 5,000 | 9.9 [9.09, 10.8] | 1.02 [0.96, 1.08] |
| 5 | 0.03 | Clustering, Bridgeman et al. | 1,273 | 5,000 | 25.5 [24.3, 26.7] | **2.61 [2.40, 2.85]** |
| 5 | 0.03 | Union-find, qLDPC | 1,402 | 5,000 | 28 [26.8, 29.3] | **2.88 [2.66, 3.12]** |
| 5 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 135 | 5,000 | 2.7 [2.27, 3.19] | **0.28 [0.24, 0.32]** |
| 5 | 0.03 | BP+OSD, the same with order 0 | 141 | 5,000 | 2.82 [2.38, 3.32] | **0.29 [0.25, 0.34]** |
| 7 | 0.01 | QUTRIC union-find | 2 | 5,000 | 0.04 [0.00484, 0.144] |  |
| 7 | 0.01 | Clustering, our code | 3 | 5,000 | 0.06 [0.0124, 0.175] | 1.50 [0.67, 3.34] |
| 7 | 0.01 | Clustering, Bridgeman et al. | 89 | 5,000 | 1.78 [1.43, 2.19] | **44.50 [11.30, 175.17]** |
| 7 | 0.01 | Union-find, qLDPC | 28 | 5,000 | 0.56 [0.372, 0.808] | **14.00 [3.50, 55.98]** |
| 7 | 0.01 | BP+OSD, qutrit-depth5-qldpc | 1 | 5,000 | 0.02 [0.000506, 0.111] | 0.50 [0.13, 2.00] |
| 7 | 0.01 | BP+OSD, the same with order 0 | 1 | 5,000 | 0.02 [0.000506, 0.111] | 0.50 [0.13, 2.00] |
| 7 | 0.02 | QUTRIC union-find | 46 | 5,000 | 0.92 [0.674, 1.23] |  |
| 7 | 0.02 | Clustering, our code | 53 | 5,000 | 1.06 [0.795, 1.38] | 1.15 [0.93, 1.43] |
| 7 | 0.02 | Clustering, Bridgeman et al. | 510 | 5,000 | 10.2 [9.37, 11.1] | **11.09 [8.28, 14.84]** |
| 7 | 0.02 | Union-find, qLDPC | 879 | 5,000 | 17.6 [16.5, 18.7] | **19.11 [14.38, 25.39]** |
| 7 | 0.02 | BP+OSD, qutrit-depth5-qldpc | 3 | 5,000 | 0.06 [0.0124, 0.175] | **0.07 [0.02, 0.20]** |
| 7 | 0.02 | BP+OSD, the same with order 0 | 3 | 5,000 | 0.06 [0.0124, 0.175] | **0.07 [0.02, 0.20]** |
| 7 | 0.03 | QUTRIC union-find | 338 | 5,000 | 6.76 [6.08, 7.49] |  |
| 7 | 0.03 | Clustering, our code | 410 | 5,000 | 8.2 [7.45, 9] | **1.21 [1.12, 1.31]** |
| 7 | 0.03 | Clustering, Bridgeman et al. | 1,563 | 5,000 | 31.3 [30, 32.6] | **4.62 [4.16, 5.14]** |
| 7 | 0.03 | Union-find, qLDPC | 2,810 | 5,000 | 56.2 [54.8, 57.6] | **8.31 [7.50, 9.21]** |
| 7 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 59 | 5,000 | 1.18 [0.899, 1.52] | **0.17 [0.14, 0.22]** |
| 7 | 0.03 | BP+OSD, the same with order 0 | 64 | 5,000 | 1.28 [0.987, 1.63] | **0.19 [0.15, 0.24]** |

### noisy-large

| L | p | Decoder | Failures | Shots | Rate (%) | Ratio to QUTRIC |
| --- | --- | --- | --- | --- | --- | --- |
| 9 | 0.02 | QUTRIC union-find | 15 | 4,000 | 0.375 [0.21, 0.618] |  |
| 9 | 0.02 | Clustering, our code | 23 | 4,000 | 0.575 [0.365, 0.862] | 1.53 [0.96, 2.46] |
| 9 | 0.02 | Clustering, Bridgeman et al. | 361 | 4,000 | 9.03 [8.15, 9.96] | **24.07 [14.44, 40.12]** |
| 9 | 0.02 | BP+OSD, qutrit-depth5-qldpc | 0 | 4,000 | 0 [0, 0.0922] | too few failures |
| 9 | 0.03 | QUTRIC union-find | 225 | 4,000 | 5.62 [4.93, 6.38] |  |
| 9 | 0.03 | Clustering, our code | 318 | 4,000 | 7.95 [7.13, 8.83] | **1.41 [1.26, 1.59]** |
| 9 | 0.03 | Clustering, Bridgeman et al. | 1,599 | 4,000 | 40 [38.5, 41.5] | **7.11 [6.26, 8.07]** |
| 9 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 21 | 4,000 | 0.525 [0.325, 0.801] | **0.09 [0.06, 0.14]** |
| 11 | 0.02 | QUTRIC union-find | 4 | 4,000 | 0.1 [0.0273, 0.256] |  |
| 11 | 0.02 | Clustering, our code | 11 | 4,000 | 0.275 [0.137, 0.492] | **2.75 [1.13, 6.67]** |
| 11 | 0.02 | Clustering, Bridgeman et al. | 375 | 4,000 | 9.38 [8.49, 10.3] | **93.75 [35.09, 250.45]** |
| 11 | 0.02 | BP+OSD, qutrit-depth5-qldpc | 0 | 4,000 | 0 [0, 0.0922] | too few failures |
| 11 | 0.03 | QUTRIC union-find | 208 | 4,000 | 5.2 [4.53, 5.93] |  |
| 11 | 0.03 | Clustering, our code | 349 | 4,000 | 8.72 [7.87, 9.64] | **1.68 [1.48, 1.91]** |
| 11 | 0.03 | Clustering, Bridgeman et al. | 1,880 | 4,000 | 47 [45.4, 48.6] | **9.04 [7.91, 10.33]** |
| 11 | 0.03 | BP+OSD, qutrit-depth5-qldpc | 9 | 4,000 | 0.225 [0.103, 0.427] | **0.04 [0.02, 0.08]** |

## Decoding time

Microseconds per shot on one core of a Intel(R) Xeon(R) Processor @ 2.60GHz, for decoding alone: the median of five repeats, with their range. QUTRIC's row for the same workload sets the ratio.

| Noise | L | p | Decoder | Language | µs per shot | Time against QUTRIC in Rust |
| --- | --- | --- | --- | --- | --- | --- |
| perfect | 5 | 0.05 | QUTRIC union-find | Rust | 0.468 [0.466, 0.51] | 1 |
| perfect | 5 | 0.05 | QUTRIC union-find, readable version | Python | 89.4 [84.4, 109] | 191 |
| perfect | 5 | 0.05 | Clustering, our code | Rust | 0.405 [0.387, 0.425] | 0.864 |
| perfect | 5 | 0.05 | Clustering, Bridgeman et al. | Python | 97.9 [96.1, 114] | 209 |
| perfect | 5 | 0.05 | BP+OSD, qutrit-depth5-qldpc | Rust | 36.3 [35.9, 37.5] | 77.5 |
| perfect | 5 | 0.05 | BP+OSD, the same with order 0 | Rust | 35 [34.3, 39.8] | 74.7 |
| perfect | 5 | 0.05 | Greedy fusion, ttc-simulator | TypeScript | 13 [12.6, 13.2] | 27.7 |
| perfect | 5 | 0.05 | Union-find, qLDPC | Python | 210 [201, 215] | 449 |
| perfect | 5 | 0.05 | Renormalization, QTop | Python 2 | 363 [349, 390] | 776 |
| perfect | 5 | 0.05 | Integer program, qLDPC | Python, HiGHS | 4.57e+04 [4.27e+04, 4.99e+04] | 9.76e+04 |
| perfect | 5 | 0.05 | Integer program, Spencer et al. | Python, CBC | 5.87e+04 [5.56e+04, 6e+04] | 1.25e+05 |
| perfect | 5 | 0.11 | QUTRIC union-find | Rust | 0.853 [0.834, 0.901] | 1 |
| perfect | 5 | 0.11 | QUTRIC union-find, readable version | Python | 122 [110, 134] | 143 |
| perfect | 5 | 0.11 | Clustering, our code | Rust | 0.924 [0.906, 0.963] | 1.08 |
| perfect | 5 | 0.11 | Clustering, Bridgeman et al. | Python | 192 [187, 226] | 225 |
| perfect | 5 | 0.11 | BP+OSD, qutrit-depth5-qldpc | Rust | 208 [200, 232] | 243 |
| perfect | 5 | 0.11 | BP+OSD, the same with order 0 | Rust | 190 [181, 199] | 223 |
| perfect | 5 | 0.11 | Greedy fusion, ttc-simulator | TypeScript | 21 [19.8, 23.3] | 24.6 |
| perfect | 5 | 0.11 | Union-find, qLDPC | Python | 368 [340, 401] | 431 |
| perfect | 5 | 0.11 | Renormalization, QTop | Python 2 | 890 [822, 981] | 1.04e+03 |
| perfect | 5 | 0.11 | Integer program, qLDPC | Python, HiGHS | 5.64e+04 [5.19e+04, 6.05e+04] | 6.61e+04 |
| perfect | 5 | 0.11 | Integer program, Spencer et al. | Python, CBC | 1.73e+05 [1.67e+05, 1.79e+05] | 2.02e+05 |
| perfect | 9 | 0.05 | QUTRIC union-find | Rust | 1.2 [1.17, 1.54] | 1 |
| perfect | 9 | 0.05 | QUTRIC union-find, readable version | Python | 199 [192, 206] | 165 |
| perfect | 9 | 0.05 | Clustering, our code | Rust | 1.55 [1.45, 1.84] | 1.28 |
| perfect | 9 | 0.05 | Clustering, Bridgeman et al. | Python | 325 [303, 341] | 270 |
| perfect | 9 | 0.05 | BP+OSD, qutrit-depth5-qldpc | Rust | 276 [269, 303] | 229 |
| perfect | 9 | 0.05 | BP+OSD, the same with order 0 | Rust | 252 [246, 253] | 209 |
| perfect | 9 | 0.05 | Greedy fusion, ttc-simulator | TypeScript | 76.3 [75.4, 79.8] | 63.3 |
| perfect | 9 | 0.05 | Union-find, qLDPC | Python | 431 [405, 468] | 358 |
| perfect | 9 | 0.05 | Renormalization, QTop | Python 2 | 3.47e+03 [3.3e+03, 3.67e+03] | 2.89e+03 |
| perfect | 9 | 0.11 | QUTRIC union-find | Rust | 3.17 [3.13, 3.25] | 1 |
| perfect | 9 | 0.11 | QUTRIC union-find, readable version | Python | 312 [294, 340] | 98.5 |
| perfect | 9 | 0.11 | Clustering, our code | Rust | 3.51 [3.5, 3.59] | 1.11 |
| perfect | 9 | 0.11 | Clustering, Bridgeman et al. | Python | 788 [733, 845] | 249 |
| perfect | 9 | 0.11 | BP+OSD, qutrit-depth5-qldpc | Rust | 1.36e+03 [1.32e+03, 1.38e+03] | 430 |
| perfect | 9 | 0.11 | BP+OSD, the same with order 0 | Rust | 1.14e+03 [1.11e+03, 1.23e+03] | 362 |
| perfect | 9 | 0.11 | Greedy fusion, ttc-simulator | TypeScript | 161 [156, 166] | 51 |
| perfect | 9 | 0.11 | Union-find, qLDPC | Python | 879 [866, 1.03e+03] | 278 |
| perfect | 9 | 0.11 | Renormalization, QTop | Python 2 | 1.67e+04 [1.55e+04, 2.04e+04] | 5.28e+03 |
| perfect | 13 | 0.05 | QUTRIC union-find | Rust | 2.95 [2.78, 3.12] | 1 |
| perfect | 13 | 0.05 | QUTRIC union-find, readable version | Python | 427 [368, 470] | 145 |
| perfect | 13 | 0.05 | Clustering, our code | Rust | 2.97 [2.92, 3.03] | 1.01 |
| perfect | 13 | 0.05 | Clustering, Bridgeman et al. | Python | 693 [682, 794] | 235 |
| perfect | 13 | 0.05 | BP+OSD, qutrit-depth5-qldpc | Rust | 1.09e+03 [1.08e+03, 1.15e+03] | 370 |
| perfect | 13 | 0.05 | BP+OSD, the same with order 0 | Rust | 989 [973, 1.05e+03] | 335 |
| perfect | 13 | 0.05 | Greedy fusion, ttc-simulator | TypeScript | 320 [305, 323] | 108 |
| perfect | 13 | 0.05 | Union-find, qLDPC | Python | 994 [932, 1.17e+03] | 337 |
| perfect | 13 | 0.05 | Renormalization, QTop | Python 2 | 2.57e+04 [2.54e+04, 2.83e+04] | 8.73e+03 |
| perfect | 13 | 0.11 | QUTRIC union-find | Rust | 6.75 [6.63, 6.9] | 1 |
| perfect | 13 | 0.11 | QUTRIC union-find, readable version | Python | 751 [725, 828] | 111 |
| perfect | 13 | 0.11 | Clustering, our code | Rust | 9.86 [8.82, 10.3] | 1.46 |
| perfect | 13 | 0.11 | Clustering, Bridgeman et al. | Python | 1.9e+03 [1.78e+03, 1.93e+03] | 281 |
| perfect | 13 | 0.11 | BP+OSD, qutrit-depth5-qldpc | Rust | 3.46e+03 [3.38e+03, 3.56e+03] | 513 |
| perfect | 13 | 0.11 | BP+OSD, the same with order 0 | Rust | 3.02e+03 [2.85e+03, 3.11e+03] | 447 |
| perfect | 13 | 0.11 | Greedy fusion, ttc-simulator | TypeScript | 698 [688, 737] | 103 |
| perfect | 13 | 0.11 | Union-find, qLDPC | Python | 2.27e+03 [2.18e+03, 2.75e+03] | 336 |
| perfect | 13 | 0.11 | Renormalization, QTop | Python 2 | 1.29e+05 [1.23e+05, 1.32e+05] | 1.91e+04 |
| perfect | 25 | 0.05 | QUTRIC union-find | Rust | 9.28 [9.22, 9.41] | 1 |
| perfect | 25 | 0.05 | QUTRIC union-find, readable version | Python | 1.4e+03 [1.33e+03, 1.47e+03] | 151 |
| perfect | 25 | 0.05 | Clustering, our code | Rust | 11.9 [11.6, 11.9] | 1.28 |
| perfect | 25 | 0.05 | Clustering, Bridgeman et al. | Python | 2.67e+03 [2.56e+03, 2.74e+03] | 288 |
| perfect | 25 | 0.05 | BP+OSD, qutrit-depth5-qldpc | Rust | 9.98e+03 [9.75e+03, 1.03e+04] | 1.08e+03 |
| perfect | 25 | 0.05 | BP+OSD, the same with order 0 | Rust | 8.99e+03 [8.61e+03, 9.39e+03] | 968 |
| perfect | 25 | 0.05 | Greedy fusion, ttc-simulator | TypeScript | 4.54e+03 [4.49e+03, 4.71e+03] | 489 |
| perfect | 25 | 0.11 | QUTRIC union-find | Rust | 27.5 [27.2, 28.1] | 1 |
| perfect | 25 | 0.11 | QUTRIC union-find, readable version | Python | 2.53e+03 [2.52e+03, 2.9e+03] | 92 |
| perfect | 25 | 0.11 | Clustering, our code | Rust | 44.2 [43, 44.7] | 1.61 |
| perfect | 25 | 0.11 | Clustering, Bridgeman et al. | Python | 8.34e+03 [8.15e+03, 8.82e+03] | 304 |
| perfect | 25 | 0.11 | BP+OSD, qutrit-depth5-qldpc | Rust | 1.46e+04 [1.38e+04, 1.49e+04] | 529 |
| perfect | 25 | 0.11 | BP+OSD, the same with order 0 | Rust | 1.2e+04 [1.17e+04, 1.22e+04] | 435 |
| perfect | 25 | 0.11 | Greedy fusion, ttc-simulator | TypeScript | 1.73e+04 [1.68e+04, 1.8e+04] | 631 |
| noisy | 5 | 0.01 | QUTRIC union-find | Rust | 0.676 [0.666, 0.846] | 1 |
| noisy | 5 | 0.01 | QUTRIC union-find, readable version | Python | 293 [270, 303] | 434 |
| noisy | 5 | 0.01 | Clustering, our code | Rust | 0.836 [0.794, 0.923] | 1.24 |
| noisy | 5 | 0.01 | Clustering, Bridgeman et al. | Python | 246 [227, 263] | 363 |
| noisy | 5 | 0.01 | BP+OSD, qutrit-depth5-qldpc | Rust | 169 [167, 170] | 250 |
| noisy | 5 | 0.01 | BP+OSD, the same with order 0 | Rust | 171 [163, 182] | 252 |
| noisy | 5 | 0.01 | Union-find, qLDPC | Python | 287 [275, 310] | 425 |
| noisy | 5 | 0.03 | QUTRIC union-find | Rust | 2.34 [2.33, 2.42] | 1 |
| noisy | 5 | 0.03 | QUTRIC union-find, readable version | Python | 382 [369, 422] | 163 |
| noisy | 5 | 0.03 | Clustering, our code | Rust | 2.82 [2.79, 2.94] | 1.21 |
| noisy | 5 | 0.03 | Clustering, Bridgeman et al. | Python | 650 [617, 710] | 278 |
| noisy | 5 | 0.03 | BP+OSD, qutrit-depth5-qldpc | Rust | 1.43e+03 [1.37e+03, 1.47e+03] | 614 |
| noisy | 5 | 0.03 | BP+OSD, the same with order 0 | Rust | 1.28e+03 [1.27e+03, 1.31e+03] | 549 |
| noisy | 5 | 0.03 | Union-find, qLDPC | Python | 812 [799, 823] | 348 |
| noisy | 9 | 0.01 | QUTRIC union-find | Rust | 3.66 [3.48, 3.68] | 1 |
| noisy | 9 | 0.01 | QUTRIC union-find, readable version | Python | 1.47e+03 [1.46e+03, 1.57e+03] | 402 |
| noisy | 9 | 0.01 | Clustering, our code | Rust | 5.01 [4.62, 6.25] | 1.37 |
| noisy | 9 | 0.01 | Clustering, Bridgeman et al. | Python | 1.34e+03 [1.29e+03, 1.53e+03] | 367 |
| noisy | 9 | 0.01 | BP+OSD, qutrit-depth5-qldpc | Rust | 3.88e+03 [3.68e+03, 3.89e+03] | 1.06e+03 |
| noisy | 9 | 0.01 | BP+OSD, the same with order 0 | Rust | 3.47e+03 [3.39e+03, 3.56e+03] | 948 |
| noisy | 9 | 0.03 | QUTRIC union-find | Rust | 13.7 [13.5, 13.9] | 1 |
| noisy | 9 | 0.03 | QUTRIC union-find, readable version | Python | 2.07e+03 [2e+03, 2.1e+03] | 151 |
| noisy | 9 | 0.03 | Clustering, our code | Rust | 16.2 [15.7, 17] | 1.18 |
| noisy | 9 | 0.03 | Clustering, Bridgeman et al. | Python | 5.02e+03 [4.86e+03, 5.27e+03] | 366 |
| noisy | 9 | 0.03 | BP+OSD, qutrit-depth5-qldpc | Rust | 2.11e+04 [1.98e+04, 2.22e+04] | 1.54e+03 |
| noisy | 9 | 0.03 | BP+OSD, the same with order 0 | Rust | 2e+04 [1.91e+04, 2.05e+04] | 1.46e+03 |
