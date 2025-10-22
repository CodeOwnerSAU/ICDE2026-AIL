#include "Graph.h"

void Graph::Init_IGTree_Index(const char *IGTreeIndex, const char *IgTreeMIND, const char *IGTreePath){
//    vector<int> T;
//    for(int i=0;i<nodeNum;i++){
//        T.push_back(i);
//    }
    METIS_SetDefaultOptions(options);
    options[METIS_OPTION_PTYPE] = METIS_PTYPE_KWAY; // _RB
    options[METIS_OPTION_OBJTYPE] = METIS_OBJTYPE_CUT; // _VOL
    options[METIS_OPTION_CTYPE] = METIS_CTYPE_SHEM; // _RM
    options[METIS_OPTION_IPTYPE] = METIS_IPTYPE_RANDOM; // _GROW _EDGE _NODE
    options[METIS_OPTION_RTYPE] = METIS_RTYPE_FM; // _GREEDY _SEP2SIDED _SEP1SIDED
    // options[METIS_OPTION_NCUTS] = 1;
    // options[METIS_OPTION_NITER] = 10;
    /* balance factor, used to be 500 */
    options[METIS_OPTION_UFACTOR] = 500;
    // options[METIS_OPTION_MINCONN];
    options[METIS_OPTION_CONTIG] = 1;
    // options[METIS_OPTION_SEED];
    options[METIS_OPTION_NUMBERING] = 0;
    // options[METIS_OPTION_DBGLVL] = 0;

    FILE *fin= fopen(IGTreeIndex,"rb");
    int *buf=new int[this->nodeNum];
    int count_borders, count_children, count_leafnodes;
    bool isleaf;
    int father;
    GTree.clear();
    while( fread( &count_borders, sizeof(int), 1, fin ) ){
        TreeNode tn;
        // borders
        tn.borders.clear();
        fread( buf, sizeof(int), count_borders, fin );
        for ( int i = 0; i < count_borders; i++ ){
            tn.borders.push_back(buf[i]);
        }
        // children
        fread( &count_children, sizeof(int), 1, fin );
        fread( buf, sizeof(int), count_children, fin );
        for ( int i = 0; i < count_children; i++ ){
            tn.children.push_back(buf[i]);
        }
        // isleaf
        fread( &isleaf, sizeof(bool), 1, fin );
        tn.isleaf = isleaf;
        // leafnodes
        fread( &count_leafnodes, sizeof(int), 1, fin );
        fread( buf, sizeof(int), count_leafnodes, fin );
        for ( int i = 0; i < count_leafnodes; i++ ){
            tn.leafnodes.push_back(buf[i]);
//            if(std::find(T.begin(), T.end(),buf[i])==T.end()){
//                cout<<"error"<<endl;
//            }
        }
        // father
        fread( &father, sizeof(int), 1, fin );
        tn.father = father;
        GTree.push_back(tn);
    }
    fclose(fin);
    int count;
    fin = fopen( IGTreePath, "rb" );
    int pos = 0;
    gtreepath.resize(nodeNum);
    while( fread( &count, sizeof(int), 1, fin ) ){
        fread( buf, sizeof(int), count, fin );
        // clear gtreepath
        gtreepath[pos].clear();
        //Nodes[pos].gtreepath.clear();
        for ( int i = 0; i < count; i++ ){
            gtreepath[pos].push_back( buf[i] );
        }
        // pos increase
        pos ++;
    }
    fclose(fin);
    delete[] buf;
    //save keywords info into IGTree
    //setIGTreeNodeKeyword(0);
    Load_IGTree_MIND(IgTreeMIND);
    cout<<"IG-Tree Index load finished"<<endl;
}
void Graph::Load_IGTree_MIND(const char *IGTreeMIND){
    FILE* fin = fopen( IGTreeMIND, "rb" );
    int* buf;
    int count, pos = 0;
    while( fread( &count, sizeof(int), 1, fin ) ){
        // union borders
        buf = new int[count];
        fread( buf, sizeof(int), count, fin );
        GTree[pos].union_borders.clear();
        for ( int i = 0; i < count; i++ ){
            GTree[pos].union_borders.push_back(buf[i]);
        }
        delete[] buf;
        // mind
        fread( &count, sizeof(int), 1, fin );
        buf = new int[count];
        fread( buf, sizeof(int), count, fin );
        GTree[pos].mind.clear();
        for ( int i = 0; i < count; i++ ){
            GTree[pos].mind.push_back(buf[i]);
        }
        pos++;
        delete[] buf;
    }
    fclose(fin);
}
bitset<KIND> Graph::setIGTreeNodeKeyword(int k) {
    if(GTree[k].isleaf){
        for(int i=0;i<GTree[k].leafnodes.size();i++)
            GTree[k].Gkeyword|=Nodes[GTree[k].leafnodes[i]].keyword;
        return GTree[k].Gkeyword;
    }else{
        //bitset<20>temp;
        bitset<KIND>temp;
        temp.reset();
        for(int j=0;j<GTree[k].children.size();j++)
            GTree[k].Gkeyword|= setIGTreeNodeKeyword(GTree[k].children[j]);
        temp|=GTree[k].Gkeyword;
        return temp;
    }
}

int Graph::getLowestCommonAncestor(int s, int t) {
    int pnode=-1;
    for(int i=0,j=0;i<gtreepath[s].size(),j<gtreepath[t].size();++i,++j){
        if(gtreepath[s][i]==gtreepath[t][j])
        {
            pnode = gtreepath[s][i];
        }
    }
    return pnode;
}

/**
 * get POI list use IGTree save in POICoordinate
 * @param s
 * @param t
 * @param queryKey
 * @param POICoordinate
 */
void Graph::getPOICoordinate(int s, int t, vector<int> queryKey, vector<int> &POICoordinate) {
    int LCA=getLowestCommonAncestor(s,t);
    //cout<<LCA<<endl;
//    if((GTree[0].Gkeyword&QueryBit).count()<QueryBit.count()){
//        cout<<"error"<<endl;
//    }
    while((QueryBit & GTree[LCA].Gkeyword).count() != QueryBit.count())
    {
        LCA = GTree[LCA].father;
    }

    vector<int> satTemp;
    getSAT(LCA,satTemp);
    vector<int> neset;
    neset.clear();
    bitset<KIND> list;
    POICoordinate=satTemp;

}
/**
 * get all POI point in leafNode in IGTree
 * @param LCA
 * @param satTemp
 */
void Graph::getSAT(int LCA,vector<int> &satTemp) {
    vector<int>node;
    node.clear();
    //bitset<KIND> Bit;
    if(GTree[LCA].isleaf){
        for(int j=0;j<GTree[LCA].leafnodes.size();j++){
            node.push_back(GTree[LCA].leafnodes[j]);
            if((NodesBit[GTree[LCA].leafnodes[j]]&QueryBit).count()>0){
                satTemp.push_back(GTree[LCA].leafnodes[j]);
                //Bit|=(NodesBit[GTree[LCA].leafnodes[j]]&QueryBit);
            }
        }
        //satTemp.insert(satTemp.end(),node.begin(),node.end());
    }
    for(int i=0;i<GTree[LCA].children.size();i++){
        getSAT(GTree[LCA].children[i],satTemp);
    }
}
int Graph::generateMultPath(int s,int t,int pathNum, vector<pair<int,vector<int>>> &allPath,vector<int> greedyPath,map<int,vector<int>> keyNodeMap,vector<vector<int>> &vPaths,vector<int> &vPathsDis){
    int count=0;
    if(((pathNum)%(greedyPath.size() - 3))!=0){
        count=1;
    }
    int eachNodeKum=((pathNum)/(greedyPath.size() - 3));
    if(eachNodeKum==0){
        eachNodeKum=1;
    }
        bitset<KIND> currentBit;
        for(int i=1;i<=greedyPath.size()-3;i++) {
            map<int,vector<int>> keyMap=keyNodeMap;
            int forNum=eachNodeKum;
            if(count==1&&i==greedyPath.size()-3){
                forNum=pathNum-(greedyPath.size()-4)*eachNodeKum;
            }
            for (int j = 0; j <forNum; j++) {
                int feasible=1;
                currentBit |= NodesBit[greedyPath[i]] & QueryBit;
                bitset<KIND> uncover = (QueryBit ^ currentBit);
                vector<int> currentPath(greedyPath.begin(), greedyPath.begin() + i + 1);
                vector<int> newPOI(greedyPath.begin() + 1, greedyPath.begin() + i + 1);
                int num = uncover.count();
                int flag = 0;

                while (uncover.count() != 0) {
                    if(num==0){
                        feasible=0;
                        break;
                    }
                    vector<int> POIs;
                    vector<int> bestPOIList;
                    int bestPOI;
                    int POIDis = INT_MAX;
                    for (auto node: keyMap[num]) {
                        if ((NodesBit[node] & uncover).count() != 0) {
                            int dis = distanceQuery(s + 1, node + 1) + distanceQuery(node + 1, t + 1);
                            if (dis < POIDis) {
                                flag = 1;
                                POIDis = dis;
                                bestPOI = node;
                            }
                        }
                    }
                    if (flag == 1) {
                        keyMap[num].erase(std::find(keyMap[num].begin(), keyMap[num].end(), bestPOI));
                    }
                    if (flag == 0) {
                        num--;
                    } else {
                        newPOI.push_back(bestPOI);
                        uncover ^= NodesBit[bestPOI] & QueryBit & uncover;
                        num = uncover.count();
                        flag=0;
                    }
                }
                if(feasible==0){
                    break;
                }
                vector<int> path;
                int pathDis = buildGreedyPath(s, t, newPOI, path);
                vPaths.push_back(path);
                vPathsDis.push_back(PruneRepeatedPoiPath(path));
                allPath.emplace_back(pathDis,path);
            }
        }
}
void Graph::getKPathByIGTree(int s,int t,int K,vector<int> POICandidate,vector<vector<int>> &vkPath,vector<int> &vkPathDis){
    vector<vector<int>> kPath;
    vector<int> kPathDis;
    vector<int> PrunedPOIList;
    vector<int> GPath;
    vector<int> GpathS;
    vector<int> GpathT;

    //first Greedy path
    buildGreedyPath(s,t,POICandidate,GpathS);
    int disA=PruneRepeatedPoiPath(GpathS);
//    if(K==1){
//      vkPath.push_back(GpathS);
//      vkPathDis.push_back(disA);
//      return;
//    }
    //second Greey path
    buildGreedyPath(t,s,POICandidate,GpathT);
    int disB=PruneRepeatedPoiPath(GpathT);
    int pathDis=0;

    if(disA<=disB){
        GPath=GpathS;
        pathDis=disA;
    } else{
        GPath=GpathT;
        pathDis=disB;
    }
    if(K==1){
        //vkPath.push_back(GpathS);
        //vkPathDis.push_back(disA);
       vkPath.push_back(GPath);
       vkPathDis.push_back(pathDis);
        //return Top-1 path
        return;
    }
    //build MAP
    map<int,vector<int>> keyNodeMap;
    for(int i=0;i<QueryBit.count();i++){
        vector<int> l;
        keyNodeMap.insert({i+1,l});
    }
    for(auto node:POICandidate){
        int count=(NodesBit[node]&QueryBit).count();
        keyNodeMap[count].push_back(node);
    }
    //save all path first is pathDis ,second is path
    vector<pair<int,vector<int>>> allPath;
    if(K<GPath.size()-3){
        //only one
        generateMultPath(s,t,K, allPath,GPath,keyNodeMap,kPath,kPathDis);
    }else{
        generateMultPath(s,t,K,allPath,GPath,keyNodeMap,kPath,kPathDis);
        kPath.clear();
        kPathDis.clear();
        std::reverse(GPath.begin(), GPath.end());
        generateMultPath(t,s,K,allPath,GPath,keyNodeMap,kPath,kPathDis);
    }
    allPath.emplace_back(disA,GpathS);
    allPath.emplace_back(disB,GpathT);
    //sort select top-K path
    sort(allPath.begin(),allPath.end());
    int count=0;
    for(int i=0;i<allPath.size();i++){
        if(vkPath.size()==K)
            break;
        if(std::find(vkPathDis.begin(), vkPathDis.end(),allPath[i].first)==vkPathDis.end()){
            vkPath.push_back(allPath[i].second);
            vkPathDis.push_back(allPath[i].first);
        }
    }
}
int Graph::buildGreedyPath(int startNode,int endNode,vector<int> POICandidate,vector<int> &Gpath){
    int pathDis=0;
    bitset<KIND> uncover=QueryBit;
    int currentNode=startNode;
    Gpath.clear();
    Gpath.push_back(startNode);
    int c=0;
    if(!POICandidate.empty()){
        while (uncover.count()>0){
            int NNdis=INT_MAX;
            int NNPOI;
            for(auto i=POICandidate.begin();i!=POICandidate.end();i++){
                if(std::find(Gpath.begin(), Gpath.end(),*i)==Gpath.end()&&
                        (uncover&NodesBit[*i]).count()>0){
                    int dis= distanceQuery(currentNode+1,*i+1);
                    if(dis<NNdis){
                        NNdis=dis;
                        NNPOI=*i;
                    }
                }
            }
            pathDis+= distanceQuery(currentNode+1,NNPOI+1);
            Gpath.push_back(NNPOI);
            uncover^=(QueryBit&NodesBit[NNPOI]&uncover);
            currentNode=NNPOI;
        }
    }
    pathDis+= distanceQuery(currentNode+1,endNode+1);
    Gpath.push_back(endNode);
    //cout<<"finsh"<<endl;
    return pathDis;
}
void Graph::RouteReArrangement(int s,int t,vector<int>& history_resultPath,int & history_path_dis,vector<int>& new_resultPath,int & new_resultPath_dis){
    new_resultPath.clear();
    new_resultPath_dis=0;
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
    for(int i=0;i<new_resultPath.size()-1;i++){
        new_resultPath_dis+= distanceQuery(new_resultPath[i]+1,new_resultPath[i+1]+1);
    }
}
void Graph::IGTree_NN(int s,int t,vector<int> QueryList,vector<int> &resultPath,int &resultPathLength){
    vector<int> POISet;
    POISet.clear();
    getPOICoordinate(s,t,QueryList,POISet);
    vector<int> ResultPath1;
    vector<int> ResultPath2;
    int Path1=buildGreedyPath(s,t,POISet,ResultPath1);
    int Path2=buildGreedyPath(t,s,POISet,ResultPath2);
    resultPathLength=(Path1<Path2)? Path1:Path2;
    vector<int> newPath;
    int newPathDis;
    RouteReArrangement(s,t,ResultPath1,Path1,newPath,newPathDis);
//    if(Path1<Path2){
//        RouteReArrangement(s,t,ResultPath1,Path1,newPath,newPathDis);
//    } else{
//        RouteReArrangement(t,s,ResultPath2,Path2,newPath,newPathDis);
//    }
    resultPath=newPath;
    resultPathLength=newPathDis;
    //resultPathLength=buildGreedyPath(s,t,POISet,resultPath);
}
void Graph::IGTree_MS(int s,int t,vector<int> QueryList,vector<int> &resultPath,int &resultPathLength){
    vector<int> ResultPath1;
    vector<int> ResultPath2;
    vector<int> POISet;
    POISet.clear();
    getPOICoordinate(s,t,QueryList,POISet);
    bitset<KIND> PBit;
    map<int,vector<pair<int,int>>> kwMap;
    int MAXover=0;
    for(auto node:POISet){
        int count=(NodesBit[node]&QueryBit).count();
        if(count>MAXover){
            MAXover=count;
        }
        kwMap[count].
                push_back(make_pair(distanceQuery(s+1,node+1)+ distanceQuery(node+1,t+1),node));
    }
    if(MAXover==1){
        int Path1=buildGreedyPath(s,t,POISet,ResultPath1);
        int Path2=buildGreedyPath(t,s,POISet,ResultPath2);
        resultPathLength=(Path1<Path2)? Path1:Path2;
        return;
    }
    for (auto& [key, vec] : kwMap) {
        sort(vec.begin(), vec.end(), [](const pair<int, int>& a, const pair<int, int>& b) {
            return a.first < b.first;
        });
    }
    vector<int> CPOI;
    bitset<KIND> uncover=QueryBit;
    int flag=0;
    while(uncover.count()!=0){
        for(auto data:kwMap[MAXover]){
            if((NodesBit[data.second]&uncover).count()>0){
                    CPOI.push_back(data.second);
                    uncover^=NodesBit[data.second]&uncover;
                if(uncover.count()==0){
                    break;
                }
            }
        }
        if(uncover.count()<MAXover){
            MAXover=uncover.count();
        } else{
            MAXover--;
        }
    }
    int Path1=buildGreedyPath(s,t,CPOI,ResultPath1);
    int Path2=buildGreedyPath(t,s,CPOI,ResultPath2);
    vector<int> newPath;
    int newPathDis;
    RouteReArrangement(s,t,ResultPath1,Path1,newPath,newPathDis);
//    if(Path1<Path2){
//        RouteReArrangement(s,t,ResultPath1,Path1,newPath,newPathDis);
//    } else{
//        RouteReArrangement(t,s,ResultPath2,Path2,newPath,newPathDis);
//    }
    resultPath=newPath;
    resultPathLength=newPathDis;
    //resultPathLength=(Path1<Path2)? Path1:Path2;
}