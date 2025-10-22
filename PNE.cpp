#include "graph.h"
#include "MinHeap.h"
int Graph::FindXNN(vector<int> tempPath,bitset<KIND>& pathBit,int x,vector<int> &pathxSet,vector<int> &pathxLenSet){
    int k=20;
    int resultNode,resultDis;
    int KNNNode,KNNDis;
    benchmark::heap<2, int, int> queue(nodeNum*100);
    int cou=0;
    for(auto key:QueryWord){
        if(!pathBit.test(key)){
            for(auto node:RSP[key]){
                int dis= distanceQuery(tempPath.back()+1,node+1);
                queue.update(node,dis);
                cou++;
            }
        }
    }
    //cout<<cou<<endl;
    if(queue.size()<k){
        k=queue.size();
    }
    int NNNode=0;
    for(int i=0;i<k;i++){
        queue.extract_min(KNNNode,KNNDis);
        if(i==0){
            resultNode=KNNNode;
        }
        //const bitset<150> &bitset = NodesBit[NNNode] & NodesBit[KNNNode];
        pathxSet.push_back(KNNNode);
        pathxLenSet.push_back(KNNDis);
//        if((NodesBit[NNNode]&QueryBit)==(NodesBit[KNNNode]&QueryBit)||tempPath.size()==1){
//
//        }
    }
    return resultNode;
//    if(x==1){
//        for(auto key:QueryWord){
//            if(!pathBit.test(key)){
//                for(auto node:RSP[key]){
//                    int dis= distanceQuery(tempPath.back()+1,node+1);
//                    queue.update(node, dis);
//                }
//            }
//        }
//        queue.extract_min(resultNode,resultDis);
//    } else{
//        //get endNode cover keywords
//        bitset<KIND> bit;
//        for(int i=0;i<tempPath.size()-1;i++){
//            bit&=(QueryBit&NodesBit[tempPath[i]]);
//        }
//        //get cover that endNode;
//        bit^=(NodesBit[tempPath.back()]&QueryBit);
//        for(auto key:NodeList[tempPath.back()].keywordsList){
//            if(bit.test(key)){
//                for(auto node:RSP[key]){
//                    int dis= distanceQuery(tempPath[tempPath.size()-2]+1,node+1);
//                    queue.update(node,dis);
//                }
//            }
//        }
//        for(int i=1;i<=k;i++){
//            if(k==x){
//
//            }
//            queue.extract_min(resultNode,resultDis);
//            pathxSet.push_back(resultNode);
//            pathxLenSet.push_back(resultDis);
//        }
//    }
    //return resultNode;
}

void Graph::KOSR(int ID1, int ID2, int k, vector<int> &query, vector<int> &kResults, vector<vector<int>> &vkPath) {
//maintain the path set in queue
    vector<int> vPathParent;	//for ParentID
    vector<int> vDistance;	//distance
    vector<int> vPathx; 	//x-th nearest NN
    vector< vector<int> > vPathxSet;	// for x nearest NN
    vector< vector<int> > vPathxLenSet;	// fro x nearest NN's length
    vector< vector<int> > vvPathCandidate;	 //candidate POI path
    vector< bitset<KIND> > vPathBit;  //curpath keywords binary
    vector<int> vPath;

    benchmark::heap<2, int, int> queue(nodeNum*30);  //size
    vector<int> tmpPathxSet;
    vector<int> tmpPathxLenSet;
    bitset<KIND> tmpPathBit;
    vPathParent.push_back(-1);
    vDistance.push_back(0);
    vPathBit.push_back( QueryBit & (NodesBit[ID1] | NodesBit[ID2]));
    FindNN(ID1, ID2, k, vPathBit[0], tmpPathxSet, tmpPathxLenSet);
    vPath.push_back(ID1);
    vvPathCandidate.push_back(vPath);
    vPathxSet.push_back(tmpPathxSet);
    vPathxLenSet.push_back(tmpPathxLenSet);
    vPathx.push_back(-1);
    queue.update(vvPathCandidate.size()-1, 0 );  //add the later for Heuristic algorithm
    int topPathID, topPathDistance; //flag of top
    int pcount = 0;
    while( (int)kResults.size() < k && queue.size() > 0  ){
        pcount++;
        queue.extract_min(topPathID, topPathDistance);
        bool flag = false;
        if(vPathBit[topPathID].count() == QueryBit.count()){
            kResults.push_back(topPathDistance);
            vector<int> result(vvPathCandidate[topPathID]);
            result.push_back(ID2);
            vkPath.push_back(result);
            flag = true;
        }
        int dist = 0;
        vector<int> tmpPathxSet;
        vector<int> tmpPathxLenSet;
        bitset<KIND> tmpPathBit;

        // <1> update the former one to (x+1)-th nearest neighbor
        if(vPathx[topPathID] < k-1 && topPathID != 0){	//no more than k, namely [0,k-1] space
             //cout<<"--------<1>pre one : "<<endl;
            int parent = vPathParent[topPathID];
            int x = vPathx[topPathID]+1;
            cout<<"x--------------- "<<x<<endl;
            tmpPathBit |= vPathBit[parent];
            vPath.assign(vvPathCandidate[parent].begin(), vvPathCandidate[parent].end());
            vPath.push_back(vPathxSet[topPathID][x]);
            dist = vDistance[parent] + vPathxLenSet[topPathID][x];
            vPathParent.push_back(parent);
            vvPathCandidate.push_back(vPath);
            vDistance.push_back(dist);
            vPathBit.push_back( QueryBit & (tmpPathBit | NodesBit[vPathxSet[topPathID][x]]));
            vPathxSet.push_back(vPathxSet[topPathID]);
            vPathxLenSet.push_back(vPathxLenSet[topPathID]);
            vPathx.push_back(x);
            queue.update(vvPathCandidate.size()-1, dist+ distanceQuery(vPath.back()+1,ID2+1));  //add the later for Heuristic algorithm
        }
        if(flag){
            continue;
        }
        //	<2> else form new nearest neighbor
        // cout<<"--------<2>next one : "<<endl;
        tmpPathxSet.clear();
        tmpPathxLenSet.clear();
        tmpPathBit.reset();
        tmpPathBit |= vPathBit[topPathID];
        vPath.assign(vvPathCandidate[topPathID].begin(), vvPathCandidate[topPathID].end());
        FindNN(vPath.back(), ID2, k, tmpPathBit, tmpPathxSet, tmpPathxLenSet);
        vPath.push_back(tmpPathxSet[0]);
        dist = vDistance[topPathID] + tmpPathxLenSet[0];
        vPathParent.push_back(topPathID);
        vvPathCandidate.push_back(vPath);
        vDistance.push_back(dist);
        vPathBit.push_back(QueryBit & (tmpPathBit | NodesBit[tmpPathxSet[0]]));
        vPathxSet.push_back(tmpPathxSet);
        vPathxLenSet.push_back(tmpPathxLenSet);
        vPathx.push_back(0);
        queue.update(vvPathCandidate.size() - 1, dist+ distanceQuery(vPath.back()+1,ID2+1));
    }

    // return 1;
}
void Graph::PruningKOSR(int ID1, int ID2, int k, vector<int> &query, vector<int> &kResults,
                        vector<vector<int>> &vkPath) {
    TotalPath=0;
    DomiancePath=0;
    vector<vector<int>> pathList;
    vector<int> pathListLength;
    vector<bitset<KIND>> pathListBit;
    vector<int> pathParent;
    vector<int> pathKNN;
    vector<vector<int>> pathXNNID(nodeNum);
    vector<vector<int>> pathXNNLength(nodeNum);
    vector<vector<int>> nodePathTable(nodeNum);//save each pathID that this path end node is index node
    //MinHeap minHeap;
    benchmark::heap<2, int, int> queue(nodeNum*2);
    vector<int> path;
    bitset<KIND> pathBit;
    path.clear();
    path.push_back(ID1);
    pathBit|=NodesBit[ID1]&QueryBit;
    pathList.push_back(path);
    TotalPath++;
    pathListBit.push_back(pathBit);
    pathListLength.push_back(0);
    pathParent.push_back(-1);
    pathKNN.push_back(-1);
    nodePathTable[ID1].push_back(pathList.size()-1);
//    int id=pathList.size()-1;
//    minHeap.insert({id,0});
    queue.update(pathList.size()-1,0);
    int topPathID, topPathDistance; //flag of top
    int count=0;
    int UB=INT_MAX;
    int lastK=0;
    while(vkPath.size()<k&&!queue.empty()){
//        cout<<count<<endl;
        count++;
        //pop path that distance is min
//        const Path extractMin = .extractMin();
//        topPathID=extractMin.id;
//        topPathDistance=extractMin.length;
        queue.extract_min(topPathID,topPathDistance);
        vector<int> vPath;
        vector<int> vPathEdge;
        bitset<KIND> vPathBit;
        int Dis=H2HPath(pathList[topPathID].back(),ID2,vPath,vPathEdge,vPathBit);
        if(pathListBit[topPathID].count()==QueryBit.count()) {
            //topPath is a result path
            if (std::find(kResults.begin(), kResults.end(), pathListLength[topPathID]) == kResults.end()) {
                vector<int> resultPath(pathList[topPathID]);
                kResults.push_back(pathListLength[topPathID] + distanceQuery(resultPath.back() + 1, ID2 + 1));
                resultPath.push_back(ID2);
                vkPath.push_back(resultPath);
            }
            continue;
        }
//        else if((pathListBit[topPathID]|vPathBit&QueryBit).count()==QueryBit.count()){
//            vector<int> resultPath(pathList[topPathID].begin(),pathList[topPathID].end()-1);
//            resultPath.insert(resultPath.end(),vPath.begin(),vPath.end());
//            kResults.push_back(pathListLength[topPathID]+Dis);
//            vkPath.push_back(resultPath);
//            continue;
//        }
        if(topPathID==0){
            //only extend 1NN
            vector<int> newPath(pathList[topPathID]);
            bitset<KIND> newPathBit(pathListBit[topPathID]);
            int newPathLength=pathListLength[topPathID];
            GetNN(topPathID,newPath.back(),pathListBit[topPathID],pathXNNID,pathXNNLength);
            int NN=pathXNNID[topPathID][0];
            newPath.push_back(NN);
            newPathBit|=NodesBit[NN]&QueryBit;
            newPathLength+=pathXNNLength[topPathID][0];
            pathList.push_back(newPath);
            TotalPath++;
            pathListBit.push_back(newPathBit);
            pathListLength.push_back(newPathLength);
            pathParent.push_back(topPathID);
            nodePathTable[NN].push_back(pathList.size()-1);
            pathKNN.push_back(0);//current end node is NN ,index is 0
            queue.update(pathList.size()-1,newPathLength);
//            int id=pathList.size()-1;
//            minHeap.insert({id,newPathLength+ distanceQuery(NN+1,ID2+1)});
            continue;
        } else{
            //extend two path
            //path 1 1NN
            vector<int> newPathA(pathList[topPathID]);
            bitset<KIND> newPathABit(pathListBit[topPathID]);
            int newPathLengthA=pathListLength[topPathID];
            //test dominated
            GetNN(topPathID,newPathA.back(),pathListBit[topPathID],pathXNNID,pathXNNLength);
            int NN=pathXNNID[topPathID][0];
            newPathABit=(newPathABit|NodesBit[NN])&QueryBit;
            newPathLengthA+= distanceQuery(newPathA.back()+1,NN+1);
            newPathA.push_back(NN);
            bool dominated=testDominated(nodePathTable[NN],pathList,pathListBit,pathListLength,
                                         newPathA,newPathABit,newPathLengthA);
            if(!dominated){
                pathList.push_back(newPathA);
                TotalPath++;
                pathListBit.push_back(newPathABit);
                pathListLength.push_back(newPathLengthA);
                pathParent.push_back(topPathID);
                nodePathTable[NN].push_back(pathList.size()-1);
                pathKNN.push_back(0);
//                int id=pathList.size()-1;
//                minHeap.insert({id,newPathLengthA+ distanceQuery(NN+1,ID2+1)});
                queue.update(pathList.size()-1,newPathLengthA);
                //cout<<"1NN is inserted"<<endl;
            } else{
                DomiancePath++;
            }

            //path 2 is XNN
            vector<int> newPathB(pathList[topPathID].begin(),pathList[topPathID].end()-1);
            bitset<KIND> newPathBBit(pathListBit[topPathID]^(NodesBit[pathList[topPathID].back()]&QueryBit));
            int newPathLengthB=pathListLength[topPathID]-
                    distanceQuery(pathList[topPathID][pathList[topPathID].size()-2]+1,
                                  pathList[topPathID][pathList[topPathID].size()-1]+1);
            int topPathParent=pathParent[topPathID];
            if(pathKNN[topPathID]+1>=pathXNNID[topPathParent].size()){
                continue;
            }
            int XNN=pathXNNID[topPathParent][pathKNN[topPathID]+1];
            //get new path parent
            newPathBBit=(newPathBBit|NodesBit[XNN])&QueryBit;
            newPathLengthB+= distanceQuery(newPathB.back()+1,XNN+1);
            newPathB.push_back(XNN);
            bool dominatedB= testDominated(nodePathTable[XNN],pathList,pathListBit,pathListLength,
                                         newPathB,newPathBBit,newPathLengthB);
            if(!dominatedB){
                pathList.push_back(newPathB);
                TotalPath++;
                pathListBit.push_back(newPathBBit);
                pathListLength.push_back(newPathLengthB);
                if(pathKNN[topPathID]==0){
                    pathParent.push_back(topPathID);
                } else{
                    int currentParent=topPathID;
                    while(1){
                            if(pathKNN[currentParent]==0){
                                pathParent.push_back(currentParent);
                                break;
                            } else{
                                currentParent=pathParent[currentParent];
                            }
                    }
                }
                nodePathTable[XNN].push_back(pathList.size()-1);
                pathKNN.push_back(pathKNN[topPathID]+1);
//                int id=pathList.size()-1;
//                minHeap.insert({id,newPathLengthB+ distanceQuery(XNN+1,ID2+1)});
                queue.update(pathList.size()-1,newPathLengthB);
                //cout<<"2NN is inserted"<<endl;
            } else{
                DomiancePath++;
            }
        }
    }
    processNum+=count;
    //cout<<" count time is "<<processNum<<endl;
}
void Graph::PruningKOSR_NoPrune(int ID1, int ID2, int k, vector<int> &query, vector<int> &kResults,
                        vector<vector<int>> &vkPath) {
    TotalPath=0;
    DomiancePath=0;
    vector<vector<int>> pathList;
    vector<int> pathListLength;
    vector<bitset<KIND>> pathListBit;
    vector<int> pathParent;
    vector<int> pathKNN;
    vector<vector<int>> pathXNNID(nodeNum);
    vector<vector<int>> pathXNNLength(nodeNum);
    vector<vector<int>> nodePathTable(nodeNum);//save each pathID that this path end node is index node
    //MinHeap minHeap;
    benchmark::heap<2, int, int> queue(nodeNum*2);
    vector<int> path;
    bitset<KIND> pathBit;
    path.clear();
    path.push_back(ID1);
    pathBit|=NodesBit[ID1]&QueryBit;
    pathList.push_back(path);
    TotalPath++;
    pathListBit.push_back(pathBit);
    pathListLength.push_back(0);
    pathParent.push_back(-1);
    pathKNN.push_back(-1);
    nodePathTable[ID1].push_back(pathList.size()-1);
//    int id=pathList.size()-1;
//    minHeap.insert({id,0});
    queue.update(pathList.size()-1,0);
    int topPathID, topPathDistance; //flag of top
    int count=0;
    int UB=INT_MAX;
    int lastK=0;
    while(vkPath.size()<k&&!queue.empty()){
//        cout<<count<<endl;
        count++;
        //pop path that distance is min
//        const Path extractMin = .extractMin();
//        topPathID=extractMin.id;
//        topPathDistance=extractMin.length;
        queue.extract_min(topPathID,topPathDistance);
        vector<int> vPath;
        vector<int> vPathEdge;
        bitset<KIND> vPathBit;
        int Dis=H2HPath(pathList[topPathID].back(),ID2,vPath,vPathEdge,vPathBit);
        if(pathListBit[topPathID].count()==QueryBit.count()) {
            //topPath is a result path
            if (std::find(kResults.begin(), kResults.end(), pathListLength[topPathID]) == kResults.end()) {
                vector<int> resultPath(pathList[topPathID]);
                kResults.push_back(pathListLength[topPathID] + distanceQuery(resultPath.back() + 1, ID2 + 1));
                resultPath.push_back(ID2);
                vkPath.push_back(resultPath);
            }
            continue;
        }
        else if((pathListBit[topPathID]|vPathBit&QueryBit).count()==QueryBit.count()){
            vector<int> resultPath(pathList[topPathID].begin(),pathList[topPathID].end()-1);
            resultPath.insert(resultPath.end(),vPath.begin(),vPath.end());
            kResults.push_back(pathListLength[topPathID]+Dis);
            vkPath.push_back(resultPath);
            continue;
        }
        if(topPathID==0){
            //only extend 1NN
            vector<int> newPath(pathList[topPathID]);
            bitset<KIND> newPathBit(pathListBit[topPathID]);
            int newPathLength=pathListLength[topPathID];
            GetNN(topPathID,newPath.back(),pathListBit[topPathID],pathXNNID,pathXNNLength);
            int NN=pathXNNID[topPathID][0];
            newPath.push_back(NN);
            newPathBit|=NodesBit[NN]&QueryBit;
            newPathLength+=pathXNNLength[topPathID][0];
            pathList.push_back(newPath);
            TotalPath++;
            pathListBit.push_back(newPathBit);
            pathListLength.push_back(newPathLength);
            pathParent.push_back(topPathID);
            nodePathTable[NN].push_back(pathList.size()-1);
            pathKNN.push_back(0);//current end node is NN ,index is 0
            queue.update(pathList.size()-1,newPathLength);
//            int id=pathList.size()-1;
//            minHeap.insert({id,newPathLength+ distanceQuery(NN+1,ID2+1)});
            continue;
        } else{
            //extend two path
            //path 1 1NN
            vector<int> newPathA(pathList[topPathID]);
            bitset<KIND> newPathABit(pathListBit[topPathID]);
            int newPathLengthA=pathListLength[topPathID];
            //test dominated
            GetNN(topPathID,newPathA.back(),pathListBit[topPathID],pathXNNID,pathXNNLength);
            int NN=pathXNNID[topPathID][0];
            newPathABit=(newPathABit|NodesBit[NN])&QueryBit;
            newPathLengthA+= distanceQuery(newPathA.back()+1,NN+1);
            newPathA.push_back(NN);
//            bool dominated=testDominated(nodePathTable[NN],pathList,pathListBit,pathListLength,
//                                         newPathA,newPathABit,newPathLengthA);

                pathList.push_back(newPathA);
                TotalPath++;
                pathListBit.push_back(newPathABit);
                pathListLength.push_back(newPathLengthA);
                pathParent.push_back(topPathID);
                nodePathTable[NN].push_back(pathList.size()-1);
                pathKNN.push_back(0);
//                int id=pathList.size()-1;
//                minHeap.insert({id,newPathLengthA+ distanceQuery(NN+1,ID2+1)});
                queue.update(pathList.size()-1,newPathLengthA);
                //cout<<"1NN is inserted"<<endl;
            //path 2 is XNN
            vector<int> newPathB(pathList[topPathID].begin(),pathList[topPathID].end()-1);
            bitset<KIND> newPathBBit(pathListBit[topPathID]^(NodesBit[pathList[topPathID].back()]&QueryBit));
            int newPathLengthB=pathListLength[topPathID]-
                               distanceQuery(pathList[topPathID][pathList[topPathID].size()-2]+1,
                                             pathList[topPathID][pathList[topPathID].size()-1]+1);
            int topPathParent=pathParent[topPathID];
            if(pathKNN[topPathID]+1>=pathXNNID[topPathParent].size()){
                continue;
            }
            int XNN=pathXNNID[topPathParent][pathKNN[topPathID]+1];
            //get new path parent
            newPathBBit=(newPathBBit|NodesBit[XNN])&QueryBit;
            newPathLengthB+= distanceQuery(newPathB.back()+1,XNN+1);
            newPathB.push_back(XNN);
            bool dominatedB= testDominated(nodePathTable[XNN],pathList,pathListBit,pathListLength,
                                           newPathB,newPathBBit,newPathLengthB);
                pathList.push_back(newPathB);
                TotalPath++;
                pathListBit.push_back(newPathBBit);
                pathListLength.push_back(newPathLengthB);
                if(pathKNN[topPathID]==0){
                    pathParent.push_back(topPathID);
                } else{
                    int currentParent=topPathID;
                    while(1){
                        if(pathKNN[currentParent]==0){
                            pathParent.push_back(currentParent);
                            break;
                        } else{
                            currentParent=pathParent[currentParent];
                        }
                    }
                }
                nodePathTable[XNN].push_back(pathList.size()-1);
                pathKNN.push_back(pathKNN[topPathID]+1);
//                int id=pathList.size()-1;
//                minHeap.insert({id,newPathLengthB+ distanceQuery(XNN+1,ID2+1)});
                queue.update(pathList.size()-1,newPathLengthB);
                //cout<<"2NN is inserted"<<endl;
        }
    }
    processNum+=count;
    //cout<<" count time is "<<processNum<<endl;
}
void Graph::StarKOSR(int ID1, int ID2, int k, vector<int> &query, vector<int> &kResults, vector<vector<int>> &vkPath) {
    vector<vector<int>> pathList;
    vector<int> pathListLength;
    vector<bitset<KIND>> pathListBit;
    vector<int> pathParent;
    vector<int> pathKNN;
    vector<vector<int>> pathXNNID(nodeNum);
    vector<vector<int>> pathXNNLength(nodeNum);
    vector<vector<int>> nodePathTable(nodeNum);//save each pathID that this path end node is index node
    //MinHeap minHeap;
    benchmark::heap<2, int, int> queue(nodeNum);
    vector<int> path;
    bitset<KIND> pathBit;
    path.clear();
    path.push_back(ID1);
    pathBit|=NodesBit[ID1]&QueryBit;
    pathList.push_back(path);
    pathListBit.push_back(pathBit);
    pathListLength.push_back(0);
    pathParent.push_back(-1);
    pathKNN.push_back(-1);
    nodePathTable[ID1].push_back(pathList.size()-1);
//    int id=pathList.size()-1;
//    minHeap.insert({id,0});
    queue.update(pathList.size()-1,0);
    int topPathID, topPathDistance; //flag of top
    int count=0;
    int UB=INT_MAX;
    while(vkPath.size()<k&&!queue.empty()){
        count++;
        //pop path that distance is min
        queue.extract_min(topPathID,topPathDistance);
        vector<int> vPath;
        vector<int> vPathEdge;
        bitset<KIND> vPathBit;
        if(pathListBit[topPathID].count()==QueryBit.count()){
            //topPath is a result path
            if(std::find(kResults.begin(), kResults.end(),pathListLength[topPathID])==kResults.end()){
                vector<int> resultPath(pathList[topPathID]);
                kResults.push_back(pathListLength[topPathID]+ distanceQuery(resultPath.back()+1,ID2+1));
                resultPath.push_back(ID2);
                vkPath.push_back(resultPath);
                if(pathListLength[topPathID]<UB){
                    UB=pathListLength[topPathID];
                }
            }
            continue;
        }
//        if((pathListBit[topPathID]|vPathBit&QueryBit).count()==QueryBit.count()||pathListBit[topPathID].count()==QueryBit.count()){
//            //topPath is a result path
//            if(std::find(kResults.begin(), kResults.end(),pathListLength[topPathID])==kResults.end()){
//                vector<int> resultPath(pathList[topPathID]);
//                kResults.push_back(pathListLength[topPathID]+ distanceQuery(resultPath.back()+1,ID2+1));
//                resultPath.push_back(ID2);
//                //kResults.push_back(pathListLength[topPathID]);
//                vkPath.push_back(resultPath);
//                if(pathListLength[topPathID]<UB){
//                    UB=pathListLength[topPathID];
//                }
//            }
//            continue;
//        }
        if(topPathID==0){
            //only extend 1NN
            vector<int> newPath(pathList[topPathID]);
            bitset<KIND> newPathBit(pathListBit[topPathID]);
            int newPathLength=pathListLength[topPathID];
            GetNN(topPathID,newPath.back(),pathListBit[topPathID],pathXNNID,pathXNNLength);
            int NN=pathXNNID[topPathID][0];
            newPath.push_back(NN);
            newPathBit|=NodesBit[NN]&QueryBit;
            newPathLength+=pathXNNLength[topPathID][0];
            pathList.push_back(newPath);
            pathListBit.push_back(newPathBit);
            pathListLength.push_back(newPathLength);
            pathParent.push_back(topPathID);
            nodePathTable[NN].push_back(pathList.size()-1);
            pathKNN.push_back(0);//current end node is NN ,index is 0
            queue.update(pathList.size()-1,newPathLength+distanceQuery(NN+1,ID2+1));
//            int id=pathList.size()-1;
//            minHeap.insert({id,newPathLength+ distanceQuery(NN+1,ID2+1)});
            continue;
        } else{
            //extend two path
            //path 1 1NN
            vector<int> newPathA(pathList[topPathID]);
            bitset<KIND> newPathABit(pathListBit[topPathID]);
            int newPathLengthA=pathListLength[topPathID];
            //test dominated
            GetNN(topPathID,newPathA.back(),pathListBit[topPathID],pathXNNID,pathXNNLength);
            int NN=pathXNNID[topPathID][0];
            newPathABit=(newPathABit|NodesBit[NN])&QueryBit;
            newPathLengthA+= distanceQuery(newPathA.back()+1,NN+1);
            newPathA.push_back(NN);
            bool dominated=testDominated(nodePathTable[NN],pathList,pathListBit,pathListLength,
                                         newPathA,newPathABit,newPathLengthA);
            if(!dominated){
                pathList.push_back(newPathA);
                pathListBit.push_back(newPathABit);
                pathListLength.push_back(newPathLengthA);
                pathParent.push_back(topPathID);
                nodePathTable[NN].push_back(pathList.size()-1);
                pathKNN.push_back(0);
//                int id=pathList.size()-1;
//                minHeap.insert({id,newPathLengthA+ distanceQuery(NN+1,ID2+1)});
                queue.update(pathList.size()-1,newPathLengthA+distanceQuery(NN+1,ID2+1));
                //cout<<"1NN is inserted"<<endl;
            }

            //path 2 is XNN
            vector<int> newPathB(pathList[topPathID].begin(),pathList[topPathID].end()-1);
            bitset<KIND> newPathBBit(pathListBit[topPathID]^(NodesBit[pathList[topPathID].back()]&QueryBit));
            int newPathLengthB=pathListLength[topPathID]-
                               distanceQuery(pathList[topPathID][pathList[topPathID].size()-2]+1,
                                             pathList[topPathID][pathList[topPathID].size()-1]+1);
            int topPathParent=pathParent[topPathID];
            if(pathKNN[topPathID]+1>=pathXNNID[topPathParent].size()){
                continue;
            }
            int XNN=pathXNNID[topPathParent][pathKNN[topPathID]+1];
            //get new path parent
            newPathBBit=(newPathBBit|NodesBit[XNN])&QueryBit;
            newPathLengthB+= distanceQuery(newPathB.back()+1,XNN+1);
            newPathB.push_back(XNN);
            bool dominatedB= testDominated(nodePathTable[XNN],pathList,pathListBit,pathListLength,
                                           newPathB,newPathBBit,newPathLengthB);
            if(!dominatedB){
                pathList.push_back(newPathB);
                pathListBit.push_back(newPathBBit);
                pathListLength.push_back(newPathLengthB);
                if(pathKNN[topPathID]==0){
                    pathParent.push_back(topPathID);
                } else{
                    int currentParent=topPathID;
                    while(1){
                        if(pathKNN[currentParent]==0){
                            pathParent.push_back(currentParent);
                            break;
                        } else{
                            currentParent=pathParent[currentParent];
                        }
                    }
                }
                nodePathTable[XNN].push_back(pathList.size()-1);
                pathKNN.push_back(pathKNN[topPathID]+1);
//                int id=pathList.size()-1;
//                minHeap.insert({id,newPathLengthB+ distanceQuery(XNN+1,ID2+1)});
                queue.update(pathList.size()-1,newPathLengthB+distanceQuery(XNN+1,ID2+1));
                //cout<<"2NN is inserted"<<endl;
            }
        }
    }
    processNum+=count;
}


int Graph::FindNN(int pos, int t, int k, bitset<KIND> &pathBit, vector<int> &pathxSet, vector<int> &pathxLenSet){
    // cout<<"--------------(1)FindNN:-------------------------"<<endl;
    if(pathBit.count()==QueryBit.count()){
        cout<<" -----------error !"<<endl;
        return 0;
    }
    bitset<KIND>tmpbit(pathBit);
    tmpbit &= QueryBit;
    tmpbit ^= QueryBit;
    benchmark::heap<2, int, int> queue(nodeNum*100);  //size
    int topNodeID, topNodeDistance;
    for(auto &k : QueryWord){
        if(tmpbit.test(k)){
            for(int i = 0; i < RSP[k].size(); i ++){
                int d = distanceQuery(pos+1, RSP[k][i]+1);// + S2HopQuery2(RSP[k][i], t);
                queue.update(RSP[k][i], d);
            }
        }
    }
    while(queue.size() > 0 && pathxSet.size() < k){
        queue.extract_min(topNodeID, topNodeDistance);
        pathxSet.push_back(topNodeID);
        pathxLenSet.push_back(topNodeDistance);
    }
    return pathxSet.front();
}