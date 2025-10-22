#include "graph.h"
/**
 * find K nearest POIs where at least one request in uncoverKey can be served
 * @param pid
 * @param k
 * @param uncoverKey
 * @return
 */

vector<int> Graph::getKNNPOI(int pid,int t,int k,bitset<KIND> &uncoverKey){
    std::chrono::high_resolution_clock::time_point t1;
    std::chrono::high_resolution_clock::time_point t2;
    vector<int> POIList;
    vector<pair<int,int>> temp;
    t1=std::chrono::high_resolution_clock::now();
    //cout<<RSP.size()<<endl;

    for(int i=0;i<RSP.size();i++){
        //means that this keyword in uncovered
        if(uncoverKey.test(i)==1){
            for(int j=0;j<RSP[i].size();j++){
                int dis=distanceQuery(pid+1,RSP[i][j]+1);
                temp.emplace_back(dis,RSP[i][j]);
            }
        }
    }
    t2=std::chrono::high_resolution_clock::now();
    //sort temp from small to big
    sort(temp.begin(),temp.end());
    for(int i=0;i<k;i++){
        if(POIList.size()>=temp.size()){
            break;
        }
        POIList.push_back(temp[i].second);
    }
    std::chrono::duration<double> time_span(0.0);
    time_span = std::chrono::duration_cast<std::chrono::duration<double> >(t2 - t1);
    //cout<<time_span.count()<<endl;
    return POIList;
}
/**
 * each insert a POI that can cover most uncover keyword
 * sequence is any
 * @param s
 * @param t
 * @param queryKey
 * @param resultPath
 * @return
 */
int Graph::KNN_MS(int s, int t, vector<int> queryKey,vector<int> &resultPath,int &resultPathLength) {
    resultPathLength=0;
    resultPath.clear();
    bitset<KIND> uncover=QueryBit;
    int currentNode=s;
    vector<int> vPathH2H;
    vector<int> vPathH2HEdge;
    resultPath.push_back(s);
    while(uncover.count()!=0){
        vector<int> POIList=getKNNPOI(currentNode,t,k,uncover); //s->poi+poi+t is min
        int maxCover=0;
        int poi;
        if(!POIList.empty()){
            for(int i=0;i<POIList.size();i++){
                //get uncover key num
                int count=(uncover&NodesBit[POIList[i]]).count();
                if(count>maxCover){
                    maxCover=count;
                    poi=POIList[i];
                }
            }
        }
        //get path from currentNode to poi
        //H2HPath(currentNode,poi,vPathH2H,vPathH2HEdge);
        resultPathLength+= distanceQuery(resultPath.back()+1,poi+1);
        resultPath.push_back(poi);
        //vPathH2H.clear();
        //vPathH2HEdge.clear();
        uncover^=(QueryBit&NodesBit[poi]&uncover);
        currentNode=resultPath[resultPath.size()-1];
    }
    //H2HPath(currentNode,t,vPathH2H,vPathH2HEdge);
    resultPathLength+= distanceQuery(resultPath.back()+1,t+1);
    resultPath.push_back(t);
    vector<int> finalPath;
    int finalPathResult;
    RouteReArrangement(s,t,resultPath,resultPathLength,finalPath,finalPathResult);
    resultPathLength=finalPathResult;
    return resultPathLength;
}
/**
 * get moving distance s->p+p->d for each poi in RSP[i]
 *
 * @param s
 * @param t
 * @param queryKey
 * @param resultPath
 */

int Graph::KMD_MS(int s, int t, vector<int> queryKey,vector<int> &resultPath,int &ResultPathLength_KMDMS) {
    ResultPathLength_KMDMS=0;
    resultPath.clear();
    vector<int> a;
    vector<int > b;
    //setInitKeyWords(s,t,queryKey);
    vector<int> CPOI;
    for(int i=0;i<QueryWord.size();i++) {
        vector<int> KMIN;
        vector<pair<int, int>> tempPOI;
        for (int j = 0; j < RSP[QueryWord[i]].size(); j++) {
            //int dis=DijkstraPath(s,RSP[QueryWord[i]][j])+ DijkstraPath(RSP[QueryWord[i]][j],t);
            int dis = (int) (EuclideanDistance(s, RSP[QueryWord[i]][j]) + EuclideanDistance(RSP[QueryWord[i]][j], t));
            //int dis= distanceQuery(s+1,RSP[QueryWord[i]][j]+1)+ distanceQuery(RSP[QueryWord[i]][j]+1,t+1);
            tempPOI.emplace_back(make_pair(dis, RSP[QueryWord[i]][j]));
        }
        sort(tempPOI.begin(), tempPOI.end());
        // CPOI.insert(CPOI.end(),tempPOI.begin(),tempPOI.end());
        if (tempPOI.size() <= k) {
            k = tempPOI.size();
        }
        for (int t = 0; t < k; t++) {
            KMIN.push_back(tempPOI[t].second);
            CPOI.push_back(tempPOI[t].second);
        }
    }
        vector<int> ResultPath1;
        vector<int> ResultPath2;
        vector<int> POISet;
        POISet.clear();
        bitset<KIND> PBit;
        int resultPathLength;
        map<int, vector<pair<int, int>>> kwMap;
        int MAXover = 0;
        for (auto node: CPOI) {
            int count = (NodesBit[node] & QueryBit).count();
            if (count > MAXover) {
                MAXover = count;
            }
            kwMap[count].
                    push_back(make_pair(distanceQuery(s + 1, node + 1) + distanceQuery(node + 1, t + 1), node));
        }
        if (MAXover == 1) {
            int Path1 = buildGreedyPath(s, t, CPOI, ResultPath1);
            int Path2 = buildGreedyPath(t, s, CPOI, ResultPath2);
            ResultPathLength_KMDMS = (Path1 < Path2) ? Path1 : Path2;
            return resultPathLength;
        }
        for (auto &[key, vec]: kwMap) {
            sort(vec.begin(), vec.end(), [](const pair<int, int> &a, const pair<int, int> &b) {
                return a.first < b.first;
            });
        }
        vector<int> MSCPOI;
        bitset<KIND> uncover = QueryBit;
        int flag = 0;
        while (uncover.count() != 0) {
            for (auto data: kwMap[MAXover]) {
                if ((NodesBit[data.second] & uncover).count() > 0) {
                    MSCPOI.push_back(data.second);
                    uncover ^= NodesBit[data.second] & uncover;
                    if (uncover.count() == 0) {
                        break;
                    }
                }
            }
            if (uncover.count() < MAXover) {
                MAXover = uncover.count();
            } else {
                MAXover--;
            }
        }
       int Path1;
        int Path2;
        Path1=buildGreedyPath(s, t, MSCPOI, ResultPath1);
        Path2=buildGreedyPath(t, s, MSCPOI, ResultPath2);
        if(ResultPath1<ResultPath2){
            ResultPathLength_KMDMS=Path1;
            return Path1;
        } else{
            ResultPathLength_KMDMS=Path2;
            return Path2;
        }
}
int Graph::KMD_NN(int s, int t, vector<int> queryKey,vector<int> &resultPath,int &ResultPathLength_KMDMS) {
    ResultPathLength_KMDMS=0;
    resultPath.clear();
    vector<int> a;
    vector<int > b;
    //setInitKeyWords(s,t,queryKey);
    vector<int> CPOI;
    for(int i=0;i<QueryWord.size();i++){
        vector<int> KMIN;
        vector<pair<int,int>> tempPOI;
        for(int j=0;j<RSP[QueryWord[i]].size();j++){
            //int dis=DijkstraPath(s,RSP[QueryWord[i]][j])+ DijkstraPath(RSP[QueryWord[i]][j],t);
            int dis=(int)(EuclideanDistance(s,RSP[QueryWord[i]][j])+ EuclideanDistance(RSP[QueryWord[i]][j],t));
            //int dis= distanceQuery(s+1,RSP[QueryWord[i]][j]+1)+ distanceQuery(RSP[QueryWord[i]][j]+1,t+1);
            tempPOI.emplace_back(make_pair(dis,RSP[QueryWord[i]][j]));
        }
        sort(tempPOI.begin(),tempPOI.end());
       // CPOI.insert(CPOI.end(),tempPOI.begin(),tempPOI.end());
        if(tempPOI.size()<=k){
            k=tempPOI.size();
        }
        for(int t=0;t<k;t++){
            KMIN.push_back(tempPOI[t].second);
            CPOI.push_back(tempPOI[t].second);
        }
    }
    int Path1;
    int Path2;
    Path1=buildGreedyPath(s,t,CPOI,resultPath);
//    ResultPathLength_KMDMS=Path1;
    ResultPathLength_KMDMS=Path1;
    Path2= buildGreedyPath(t,s,CPOI,resultPath);
    if(Path1<Path2){
        ResultPathLength_KMDMS=Path1;
    } else{
        ResultPathLength_KMDMS=Path2;
    }
    return ResultPathLength_KMDMS;

}
int Graph::TMD(int s, int t, vector<int> queryKey) {
    vector<int> a;
    vector<int > b;
    //setInitKeyWords(s,t,queryKey);
    vector<int> CPOI;
    for(int i=0;i<QueryWord.size();i++){
        vector<int> KMIN;
        vector<pair<int,int>> tempPOI;
        for(int j=0;j<RSP[QueryWord[i]].size();j++){
            //int dis=DijkstraPath(s,RSP[QueryWord[i]][j])+ DijkstraPath(RSP[QueryWord[i]][j],t);
            int dis=(int)(Dijkstra(s,RSP[QueryWord[i]][j])+ Dijkstra(RSP[QueryWord[i]][j],t));
            //int dis= distanceQuery(s+1,RSP[QueryWord[i]][j]+1)+ distanceQuery(RSP[QueryWord[i]][j]+1,t+1);
            tempPOI.emplace_back(make_pair(dis,RSP[QueryWord[i]][j]));
        }
        sort(tempPOI.begin(),tempPOI.end());
        if(tempPOI.size()<=k){
            k=tempPOI.size();
        }
        for(int t=0;t<k;t++){
            KMIN.push_back(tempPOI[t].second);
        }
        int maxCover=0;
        //init is the nearest POI
        int poi=KMIN[0];
        //get POI that can cover most keywords
        for(auto node:KMIN){
            int coun=(NodesBit[node]&QueryBit).count();
            if(coun>maxCover){
                maxCover=coun;
                poi=node;
            }
        }
        CPOI.push_back(poi);
    }
    return 0;
}
int Graph::TMDH2H(int s, int t, vector<int> queryKey) {
    vector<int> a;
    vector<int > b;
    //setInitKeyWords(s,t,queryKey);
    vector<int> CPOI;
    for(int i=0;i<QueryWord.size();i++){
        vector<int> KMIN;
        vector<pair<int,int>> tempPOI;
        for(int j=0;j<RSP[QueryWord[i]].size();j++){
            //int dis=DijkstraPath(s,RSP[QueryWord[i]][j])+ DijkstraPath(RSP[QueryWord[i]][j],t);
            int dis=(int)(distanceQuery(s+1,RSP[QueryWord[i]][j]+1)+ distanceQuery(RSP[QueryWord[i]][j]+1,t+1));
            //int dis= distanceQuery(s+1,RSP[QueryWord[i]][j]+1)+ distanceQuery(RSP[QueryWord[i]][j]+1,t+1);
            tempPOI.emplace_back(make_pair(dis,RSP[QueryWord[i]][j]));
        }
        sort(tempPOI.begin(),tempPOI.end());
        if(tempPOI.size()<=k){
            k=tempPOI.size();
        }
        for(int t=0;t<k;t++){
            KMIN.push_back(tempPOI[t].second);
        }
        int maxCover=0;
        //init is the nearest POI
        int poi=KMIN[0];
        //get POI that can cover most keywords
        for(auto node:KMIN){
            int coun=(NodesBit[node]&QueryBit).count();
            if(coun>maxCover){
                maxCover=coun;
                poi=node;
            }
        }
        CPOI.push_back(poi);
    }
    return 0;
}