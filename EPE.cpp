#include "graph.h"
int Graph::EMB(int s,int t,vector<int> queryKey,vector<int>& resultPath,int &ResultPathLength_EMB){
    vector<int> pathH2H;
    vector<int> H2HPathEdge;
    bitset<KIND> uncover=QueryBit;
    bitset<KIND> H2HPathBit;
    ResultPathLength_EMB=H2HPath(s,t,pathH2H,H2HPathEdge,H2HPathBit);
    resultPath=pathH2H;
    //delete keywords that shortest path has covered
    uncover^=H2HPathBit;
    if(uncover.count()==0){
        count++;
        resultPath=pathH2H;
        hasNum++;
        return ResultPathLength_EMB;
    }
    for(int i=0;i<RSP.size();i++){
        if(uncover.count()!=0&&uncover.test(i)==1){
            //cout<<RSP[i].size()<<endl;
            int minDis=999999999;
            int minPOI;
            //get POI that have min TMD
            for(int j=0;j<RSP[i].size();j++){
                int dis= distanceQuery(s+1,RSP[i][j]+1)+ distanceQuery(RSP[i][j]+1,t+1);
                if(dis<minDis){
                    minDis=dis;
                    minPOI=RSP[i][j];
                }
            }

            //get location insert into shortest path
            int location=0;
            int minDistance=999999999;
            for(int i=0;i<resultPath.size()-1;i++){
                int dis= distanceQuery(resultPath[i]+1,minPOI+1)+ distanceQuery(minPOI+1,resultPath[i+1]+1)- distanceQuery(resultPath[i]+1,resultPath[i+1]+1);
                if(dis<minDistance){
                    minDistance=dis;
                    location=i;
                }
            }
            //insert minPOI into shortest path index is location
            resultPath.insert(resultPath.begin()+location+1,minPOI);
            uncover^=(QueryBit&NodesBit[minPOI]&uncover);
            if(uncover.count()==0)
                break;
        }
    }
    ResultPathLength_EMB= getPathDistance(resultPath);
    return ResultPathLength_EMB;
}

int Graph::EPE_NOPrune(int s,int t,vector<int> queryKey,vector<int>& resultPath,int &ResultPathLength_EMB){
    ResultPathLength_EMB=0;
    resultPath.clear();
    ResultPathLength_EMB=0;
    vector<int> pathH2H;
    vector<int> POIINSP;
    bitset<KIND> uncover=QueryBit;
    bitset<KIND> H2HPathBit;
    ResultPathLength_EMB=H2HPath(s,t,pathH2H,POIINSP,H2HPathBit);
    resultPath=pathH2H;
    vector<int> insertedNode=POIINSP;
    //delete keywords that shortest path has covered
    uncover^=H2HPathBit;
    if(uncover.count()==0){
        count++;
        resultPath=pathH2H;
        hasNum++;
        return ResultPathLength_EMB;
    }
    for(int i=0;i<RSP.size();i++){
        if(uncover.count()!=0&&uncover.test(i)==1){
            //cout<<RSP[i].size()<<endl;
            int minDis=999999999;
            int minPOI;
            //get POI that have min TMD
            for(int j=0;j<RSP[i].size();j++){
                int dis= distanceQuery(s+1,RSP[i][j]+1)+ distanceQuery(RSP[i][j]+1,t+1);
                if(dis<minDis){
                    minDis=dis;
                    minPOI=RSP[i][j];
                }
            }

            //get location insert into shortest path
            int location=0;
            int minDistance=999999999;
            for(int i=0;i<resultPath.size()-1;i++){
                int dis= distanceQuery(resultPath[i]+1,minPOI+1)+ distanceQuery(minPOI+1,resultPath[i+1]+1)- distanceQuery(resultPath[i]+1,resultPath[i+1]+1);
                if(dis<minDistance){
                    minDistance=dis;
                    location=i;
                }
            }
            resultPath.insert(resultPath.begin()+location+1,minPOI);
            insertedNode.push_back(minPOI);
            uncover^=(QueryBit&NodesBit[minPOI]&uncover);
            if(uncover.count()==0)
                break;
        }
    }
    ResultPathLength_EMB= getPathDistance(resultPath);
//    vector<pair<int,int>> POIIndex;
//    for(auto node:insertedNode){
//        POIIndex.push_back(make_pair(std::distance(resultPath.begin(), std::find(resultPath.begin(), resultPath.end(),node)),node));
//    }
//    std::sort(POIIndex.begin(), POIIndex.end());
//    for(int i=0;i<POIIndex.size()-1;i++){
//        int firstNode=POIIndex[i].second;
//        int secondNode=POIIndex[i+1].second;
//        int firstIndex=POIIndex[i].first;
//        int secondIndex=POIIndex[i+1].first;
//        int POIDis=0;
//        vector<int> POIPath(resultPath.begin()+firstIndex,resultPath.begin()+secondIndex+1);
//        POIDis= getPathDistance(POIPath);
//        int spPath= distanceQuery(firstNode+1,secondNode+1);
//        if(spPath<POIDis){
//            ResultPathLength_EMB-=POIDis;
//            ResultPathLength_EMB+=spPath;
//        }
//    }

    return ResultPathLength_EMB;
}
void Graph::RouteReArrangement(int s,int t,vector<int>& history_resultPath,int & history_path_dis,vector<int>& new_resultPath,int & new_resultPath_dis){
    new_resultPath.clear();
    vector<int> h2hPath;
    vector<int> H2HEdge;
    bitset<KIND> H2HPathBit;
    int endPOINode=history_resultPath[history_resultPath.size()-2];
    H2HPath(endPOINode,t,h2hPath,H2HEdge,H2HPathBit);
    bitset<KIND> hasCover=NodesBit[endPOINode]&QueryBit;
    H2HPathBit^=hasCover;
    //no need to change
    if(H2HPathBit.count()==0){
        new_resultPath=history_resultPath;
        new_resultPath_dis=history_path_dis;
        return;
    } else{
        new_resultPath.push_back(s);
        for(int i=1;i<history_resultPath.size()-2;i++){
            if((NodesBit[history_resultPath[i]]&H2HPathBit).count()>0){
                //not insert
            } else{
                new_resultPath.push_back(history_resultPath[i]);
            }
        }
        new_resultPath.push_back(endPOINode);
    }
    new_resultPath.push_back(t);
    new_resultPath_dis= getPathDistance(new_resultPath);
}