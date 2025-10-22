# Welcome to AIL

![icde2026_logo_simple](C:\Users\Xing\Desktop\ICDE2026_Code\icde2026_logo_simple.png)

## 🚀 Welcome to the repo of AIL

The source code for the ICDE 2026 paper under review: *When the Shortest Path Collects Spatial Keywords: A Journey to Select the Best Algorithm.*

## 🏠 Overview

we build an Algorithm Integration Library (AIL) to tailor the optimal algorithm for route planning based on the current specific *ORCSK* query, considering both response time and path distance.

![AILOverview_01](C:\Users\Xing\Desktop\ICDE2026_Code\AILOverview_01.png)

## 📦 Data set

We used four datasets of real road networks, which are located in the Map CO stands for point file, which contains latitude and longitude information as well as point ID The gr file represents an edge file. For example, v 1-121904167 41974556 indicates that the latitude and longitude of the point are 121.904167 41.974556.

The Query folder stores 100000 random queries tested under each road network, including starting and ending points as well as a list of query keywords。

## 1️⃣ Index File

Due to the large size of the index file (>1GB), we do not directly provide the index file, but instead provide the source code for building the index. This can also be used to build indexes locally.

BuildH2HIndex.cpp has built an H2H index for conducting shortest distance queries.
BuildIGTreeIndex.cpp has built an IGTree index.

Please note that these two files are separate C++ projects that can be run directly

## 2️⃣ Predictive model

We used four models, which are in the folder /Model.

The code for some of the models is referenced  at  "*<u>Why do tree-based models still outperform deep learning on tabular data?* (Advances in Neural Information Processing Systems 2022)</u> " https://github.com/LeoGrin/tabular-benchmark/tree/main.

## 3️⃣ Train

 In the AIL_peak_train.csv file, each row of the table represents a query that contains features.

```
Query_ID,Start_Point,End_Point,Road_Distance,Keyword_Count,POI_Density,Query_Density,POI_Type,POI_Contain,Execution_Time,Path_Distance,OptimalID
1,93035,234870,5497208,2,2,0.010546,500,5,0.0002031560,5657805,7
```

OptimalID represents the optimal algorithm that has been assigned to the current query.

Then, preprocessing is carried out using preprocess.py, and the model is trained based on the hyperparameters in HYPERPARAMETERS.py.

