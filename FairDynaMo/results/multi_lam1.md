# Fair DynaMo prototype: n=400, k=16, churn=0.002, steps=8, seeds=3, lambda=1.0, groups=('a', 'b', 'c')

Means over all snapshots and seeds. U = max_g Q_g - min_g Q_g, F_ratio = 1 - U/|Q|, reset_frac = share of vertices dissolved to singletons, NMI against static fair Louvain of the same variant.


## Variant: fair

| method | Q | U | F_ratio | Q_min | Q_div | n_comms | seconds | reset_frac | restarts | NMI_vs_static_fair | Q_grdiv |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Louvain (static) | 0.8458 | 0.0767 | 0.9092 | 0.3648 | 0.3872 | 16.1250 | 0.0977 | 0.0000 | 1.0000 | 0.9460 | 0.2424 |
| DynaMo | 0.8459 | 0.0770 | 0.9089 | 0.3648 | 0.3872 | 16.0833 | 0.0829 | 0.5953 | 0.0000 | 0.9454 | 0.2423 |
| Fair Louvain fair (static) | 0.8096 | 0.0381 | 0.9526 | 0.3681 | 0.3742 | 16.9167 | 0.1782 | 0.0000 | 1.0000 | 1.0000 | 0.2436 |
| FairDynaMo-fair | 0.8104 | 0.0389 | 0.9517 | 0.3684 | 0.3759 | 16.7083 | 0.1488 | 0.6594 | 0.0417 | 0.9564 | 0.2438 |


DynaMo events: breach=5, fair merges=0, flip=7, life:change=3, life:grow=59, life:merge=2, life:shrink=39, life:split=2, merges=0

FairDynaMo-fair events: breach=15, fair merges=0, flip=10, life:change=15, life:grow=94, life:merge=27, life:shrink=81, life:split=25, merges=0



## Variant: group

| method | Q | U | F_ratio | Q_min | Q_div | n_comms | seconds | reset_frac | restarts | NMI_vs_static_fair | Q_grdiv |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Louvain (static) | 0.8458 | 0.0767 | 0.9092 | 0.3648 | 0.3872 | 16.1250 | 0.0922 | 0.0000 | 1.0000 | 0.9946 | 0.2424 |
| DynaMo | 0.8459 | 0.0770 | 0.9089 | 0.3648 | 0.3872 | 16.0833 | 0.0781 | 0.5953 | 0.0000 | 0.9942 | 0.2423 |
| Fair Louvain group (static) | 0.8453 | 0.0758 | 0.9102 | 0.3655 | 0.3876 | 16.0417 | 0.1123 | 0.0000 | 1.0000 | 1.0000 | 0.2429 |
| FairDynaMo-group | 0.8446 | 0.0755 | 0.9105 | 0.3654 | 0.3873 | 15.9167 | 0.1001 | 0.6398 | 0.0417 | 0.9937 | 0.2429 |


DynaMo events: breach=5, fair merges=0, flip=7, life:change=3, life:grow=59, life:merge=2, life:shrink=39, life:split=2, merges=0

FairDynaMo-group events: breach=6, fair merges=0, flip=11, life:change=5, life:grow=63, life:merge=5, life:shrink=37, life:split=4, merges=0



## Variant: grdiv

| method | Q | U | F_ratio | Q_min | Q_div | n_comms | seconds | reset_frac | restarts | NMI_vs_static_fair | Q_grdiv |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Louvain (static) | 0.8458 | 0.0767 | 0.9092 | 0.3648 | 0.3872 | 16.1250 | 0.0894 | 0.0000 | 1.0000 | 0.9929 | 0.2424 |
| DynaMo | 0.8459 | 0.0770 | 0.9089 | 0.3648 | 0.3872 | 16.0833 | 0.0791 | 0.5953 | 0.0000 | 0.9925 | 0.2423 |
| Fair Louvain grdiv (static) | 0.8449 | 0.0763 | 0.9096 | 0.3650 | 0.3878 | 16.0417 | 0.1212 | 0.0000 | 1.0000 | 1.0000 | 0.2431 |
| FairDynaMo-grdiv | 0.8451 | 0.0761 | 0.9098 | 0.3652 | 0.3876 | 16.0417 | 0.0994 | 0.6349 | 0.0417 | 0.9953 | 0.2431 |


DynaMo events: breach=5, fair merges=0, flip=7, life:change=3, life:grow=59, life:merge=2, life:shrink=39, life:split=2, merges=0

FairDynaMo-grdiv events: breach=7, fair merges=0, flip=11, life:change=3, life:grow=59, life:merge=3, life:shrink=35, life:split=2, merges=0

