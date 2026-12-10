# Fair DynaMo prototype: n=400, k=16, churn=0.002, steps=8, seeds=3, lambda=1.0, groups=(0, 1)

Means over all snapshots and seeds. U = max_g Q_g - min_g Q_g, F_ratio = 1 - U/|Q|, reset_frac = share of vertices dissolved to singletons, NMI against static fair Louvain of the same variant.


## Variant: fair

| method | Q | U | F_ratio | Q_min | Q_div | n_comms | seconds | reset_frac | restarts | NMI_vs_static_fair |
|---|---|---|---|---|---|---|---|---|---|---|
| Louvain (static) | 0.8415 | 0.4560 | 0.4579 | 0.2762 | 0.1745 | 16.0000 | 0.0932 | 0.0000 | 1.0000 | 0.7429 |
| DynaMo | 0.8415 | 0.4560 | 0.4580 | 0.2762 | 0.1745 | 16.0000 | 0.0771 | 0.6312 | 0.0000 | 0.7429 |
| Fair Louvain fair (static) | 0.6070 | 0.2040 | 0.6664 | 0.2799 | 0.1765 | 12.1250 | 0.1381 | 0.0000 | 1.0000 | 1.0000 |
| FairDynaMo-fair | 0.6062 | 0.2033 | 0.6666 | 0.2801 | 0.1767 | 12.2917 | 0.1341 | 0.7576 | 0.0833 | 0.9467 |


DynaMo events: breach=41, fair merges=0, flip=1, life:change=2, life:grow=47, life:shrink=25, merges=0

FairDynaMo-fair events: breach=24, diversity_loss=3, fair merges=0, flip=2, life:change=8, life:grow=60, life:merge=23, life:shrink=44, life:split=25, merges=0



## Variant: group

| method | Q | U | F_ratio | Q_min | Q_div | n_comms | seconds | reset_frac | restarts | NMI_vs_static_fair |
|---|---|---|---|---|---|---|---|---|---|---|
| Louvain (static) | 0.8415 | 0.4560 | 0.4579 | 0.2762 | 0.1745 | 16.0000 | 0.0870 | 0.0000 | 1.0000 | 0.9923 |
| DynaMo | 0.8415 | 0.4560 | 0.4580 | 0.2762 | 0.1745 | 16.0000 | 0.0775 | 0.6312 | 0.0000 | 0.9922 |
| Fair Louvain group (static) | 0.8409 | 0.4548 | 0.4591 | 0.2772 | 0.1757 | 15.5417 | 0.1125 | 0.0000 | 1.0000 | 1.0000 |
| FairDynaMo-group | 0.8409 | 0.4547 | 0.4592 | 0.2772 | 0.1757 | 15.5417 | 0.0976 | 0.6491 | 0.0833 | 0.9996 |


DynaMo events: breach=41, fair merges=0, flip=1, life:change=2, life:grow=47, life:shrink=25, merges=0

FairDynaMo-group events: breach=50, fair merges=0, flip=1, life:change=3, life:grow=45, life:merge=3, life:shrink=24, merges=0



## Variant: div

| method | Q | U | F_ratio | Q_min | Q_div | n_comms | seconds | reset_frac | restarts | NMI_vs_static_fair |
|---|---|---|---|---|---|---|---|---|---|---|
| Louvain (static) | 0.8415 | 0.4560 | 0.4579 | 0.2762 | 0.1745 | 16.0000 | 0.0858 | 0.0000 | 1.0000 | 0.9923 |
| DynaMo | 0.8415 | 0.4560 | 0.4580 | 0.2762 | 0.1745 | 16.0000 | 0.0769 | 0.6312 | 0.0000 | 0.9921 |
| Fair Louvain div (static) | 0.8410 | 0.4549 | 0.4589 | 0.2772 | 0.1757 | 15.5417 | 0.0900 | 0.0000 | 1.0000 | 1.0000 |
| FairDynaMo-div | 0.8410 | 0.4549 | 0.4589 | 0.2772 | 0.1757 | 15.5417 | 0.0785 | 0.6491 | 0.0833 | 1.0000 |


DynaMo events: breach=41, fair merges=0, flip=1, life:change=2, life:grow=47, life:shrink=25, merges=0

FairDynaMo-div events: breach=50, fair merges=0, flip=1, life:change=1, life:grow=48, life:merge=3, life:shrink=29, merges=0

