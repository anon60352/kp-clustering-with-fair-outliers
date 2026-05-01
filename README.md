# k-clustering-with-fair-outliers
To run, first download [Gurobi for cpp](https://www.gurobi.com/product/download-center). A [Gurobi license](https://www.gurobi.com/product/licensing) is needed.

Also, see [kclustering-with-fair-outliers-baselines]() to find .ds and to generate coreset .csv files.

## main_weighted.cpp
main_weighted.cpp takes in a weighted .in file and approximates the clustering cost for the weighted and underlying unweighted problem.

To compile and run:
```
g++ main_weighted.cpp -o main -I/home/gurobi/gurobi1301/linux64/include /home/gurobi/gurobi1301/linux64/lib/libgurobi_c++.a -L/home/gurobi/gurobi1301/linux64/lib -lgurobi130

cat 4area_area.in | LD_LIBRARY_PATH=/home/gurobi/gurobi1301/linux64/lib ./main > output
```

A weighted .in file format is as follows:
```
NUM_WEIGHTED_CLIENTS NUM_FACILITIES NUM_COLOR_WEIGHTED k dim p tau
weighted_m_1 weighted_m_2 ...

weighted_client1_coord1 weighted_client1_coord2 ... weighted_client1_color weighted_client1_weight
weighted_client2_coord1 weighted_client2_coord2 ... weighted_client2_color weighted_clie:wnt2_weight
...

facility1_coord1 facility1_coord2 ...
facility2_coord1 facility2_coord2 ...
...

NUM_UNWEIGHTED_CLIENTS NUM_COLOR_UNWEIGHTED
unweighted_m_1 unweighted_m_2 ...

unweighted_client1_coord1 unweighted_client1_coord2 ... unweighted_client1_color
unweighted_client2_coord1 unweighted_client2_coord2 ... unweighted_client2_color
...

```

## main.cpp
main.cpp takes in a .in file and approximates the clustering cost.

To compile and run:
```
g++ main.cpp -o main -I/home/gurobi/gurobi1301/linux64/include /home/gurobi/gurobi1301/linux64/lib/libgurobi_c++.a -L/home/gurobi/gurobi1301/linux64/lib -lgurobi130

cat 4area_area.in | LD_LIBRARY_PATH=/home/gurobi/gurobi1301/linux64/lib ./main > output
```

A .in file format is as follows:
```
NUM_CLIENTS NUM_FACILITIES NUM_COLOR k dim p tau
m_1 m_2 ...

client1_coord1 client1_coord2 ... client1_color 
client2_coord1 client2_coord2 ... client2_color 
...

facility1_coord1 facility1_coord2 ...
facility2_coord1 facility2_coord2 ...
...

```

## coreset_to_weighted_in.py
coreset_to_weighted_in.py takes in a .ds and a coreset .csv file from [kclustering-with-fair-outliers-baselines]() to generate a .in file for main_weighted.cpp. 

```
python weighted_csv_to_in.py --clients "./kclustering-with-fair-outliers-baselines/coreset_area.csv" --ds "./kclustering-with-fair-outliers-baselines/data/real/4area.ds" --k 10 --p 2 --tau 2.24434 --z 0.0001 --path "./k-clustering-with-fair-outliers/data/real/4area_area_weighted.in" --color-idx 0
```

## tau.py
tau.py finds the first minimum point of the approximation factor, accurate up to eps. We believe that this is the global minimum for all p, and it is consistent for p = 1 and p = 2.

```
python tau.py
p: 2
eps: 0.0001
tau:  2.244335744785869
factor:  53.00193667145482
```
