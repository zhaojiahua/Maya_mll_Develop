#include "ExportSkinClusterDatasCmd.h"
#include <maya/MGlobal.h>
#include <codecvt>

ExportSkinClusterDatas::ExportSkinClusterDatas():filePath("C:/MayaSkinWeights/") {}
ExportSkinClusterDatas::~ExportSkinClusterDatas(){}


MStatus ExportSkinClusterDatas::GetDagPathSkinCluster(const MObject& inNode, MObject& skinObj){
	MFnDagNode dagNode(inNode);
	const unsigned int childCount = dagNode.childCount();
	for(unsigned int i=0;i<childCount;++i){
		MObject childMesh=dagNode.child(i);
		if(childMesh.apiType()==MFn::kMesh){
			MItDependencyGraph dagIt_upper(childMesh,MFn::kSkinClusterFilter,MItDependencyGraph::kUpstream);
			if(!dagIt_upper.isDone()){
				skinObj = dagIt_upper.currentItem();
				return MS::kSuccess;
			}
		}
	}
	return MS::kFailure;
}

MStatus ExportSkinClusterDatas::parseArgs(const MArgList& arglist){
	//强制输入参数 flag: -f/-file <filename> --路径必须指定
	MStatus stat;
	MSyntax syn=MSyntax();
	syn.addFlag("fp","filePath",MSyntax::kString);
	syn.addFlag("cjs","combineJoints",MSyntax::kString);
	syn.makeFlagMultiUse("combineJoints");
	MArgParser argp = MArgParser(syn,arglist);
	//参数格式(将joint1,joint2,joint3的权重合并到targetJoint1同时将joint4,joint5,joint6的权重合并到targetJoint2) ExportSkinClusterDatas -fp "D:/MayaWorkingFiles/MayaSkins/" -cjs "joint1,joint2,joint3,targetJoint1" -cjs "joint4,joint5,joint6,targetJoint2"
	if(argp.isFlagSet("filePath"))stat=argp.getFlagArgument("fp",0,filePath);
	if(argp.isFlagSet("combineJoints")){
		unsigned int jointsCount=argp.numberOfFlagUses("combineJoints");
		if(jointsCount>0){
			for(unsigned int i=0;i<jointsCount;++i){
				MArgList flagArgs;
				argp.getFlagArgumentList("combineJoints",i,flagArgs);
				MString tempJoint=flagArgs.asString(0,&stat);
				orgCombJntsStr.append(tempJoint);
			}
		}
	}
	for(MString tempStr : orgCombJntsStr){
		MStringArray tempStrArray=MStringArray();
		stat=tempStr.split(',',tempStrArray);
		if(stat==MS::kSuccess) combineJointss.push_back(tempStrArray);
		else MGlobal::displayWarning(tempStr+"separate failed!");
	}
	return stat;
}

//先选目标体再选本体
MStatus ExportSkinClusterDatas::doIt( const MArgList& arglist)
{
	//解析参数,获取文件路径和要合并的权重骨骼信息
	MStatus stat = parseArgs(arglist);
	if (stat != MS::kSuccess)  return stat;

	//遍历所选择的节点,找到所有的skinCluster节点
	unsigned int skincount=0;
	MSelectionList selList;
	MGlobal::getActiveSelectionList(selList);
	MItSelectionList selIter(selList, MFn::kInvalid);
	//循环查找skinCluster节点
	for (; !selIter.isDone(); selIter.next()) {
		MDagPath currentDagPath;
		selIter.getDagPath(currentDagPath);
		MObject skinClusterNode;//skinCluster节点
		stat = GetDagPathSkinCluster(currentDagPath.node(), skinClusterNode);
		if (stat == MS::kSuccess) {
			skincount++;
			//对于每个skinCluster节点,先获取它的所有影响物体 influence objects
			MFnSkinCluster skinClusterFn(skinClusterNode);
			//所有的蒙皮权重影响体
			MDagPathArray infObjs;
			const unsigned int nInfs = skinClusterFn.influenceObjects(infObjs, &stat);
			CheckError(stat, "---->>get influenceObjects failed!");
			if (nInfs == 0) {
				stat = MS::kFailure;
				CheckError(stat, "---->>have no skincluster!");
			}

			//打开文件,准备写入
			if(currentDagPath.apiType() != MFn::kMesh)currentDagPath.extendToShape();
			MString fileFullPathStr = filePath + currentDagPath.partialPathName() + "_skinWeights.csv";
			FILE* file = nullptr;
			fopen_s(&file, fileFullPathStr.asChar(), "wb,ccs=UTF-8");
			if (!file) {
				CheckError(MS::kFailure, "---->>can't open file:" + fileFullPathStr);
				continue;
			}
			//遍历这个skinCluster节点的所有影响物
			const unsigned int nGeoms = skinClusterFn.numOutputConnections();
			for (unsigned int j = 0; j< nGeoms; ++j) {
				const unsigned int index = skinClusterFn.indexForOutputConnection(j, &stat);
				CheckError(stat, "---->>get Geometry index failed!");
				MDagPath skinPath;
				stat = skinClusterFn.getPathAtIndex(index, skinPath);
				CheckError(stat, "---->> get Skinpath failed!");
				MItGeometry GeometryIter(skinPath);//可以用来遍历polygon的vertices
				
				//提示窗口
				MProgressWindow::setTitle("Batch combining skin weights and exporting to csv");
				MProgressWindow::setInterruptable(false);
				MProgressWindow::setProgressStatus("In progress...");

				//打印出所有影响体
				MStringArray infnames=MStringArray();
				for(unsigned int i=0;i<nInfs;++i) infnames.append(infObjs[i].partialPathName());
				for(MStringArray tempStrArray:combineJointss){
					if(tempStrArray.length()<2)continue;//合并骨骼至少2个,如果等于2就类似于转移权重的功能
					MString targetJoint=tempStrArray[tempStrArray.length()-1];
					int targetJointIndex=infnames.indexOf(targetJoint);
					if(targetJointIndex<0 && targetJoint.length()>0){//如果targetJoint不在影响体里,就把targetJoint加进来
						infnames.append(targetJoint);
					}
				}
				fprintf(file, " ,");//开头第一个空格
				for (unsigned int i= 0; i < infnames.length(); ++i) {
					fprintf(file, "%s,", infnames[i].asChar());
				}
				fprintf(file, "\n");
				//开始输出每个点的权重信息
				MProgressWindow::reserve();
				MProgressWindow::setTitle(MString("Exporting skin weights for ") + currentDagPath.partialPathName());
				MProgressWindow::setInterruptable(true);
				MProgressWindow::startProgress();
				for (GeometryIter.reset(); !GeometryIter.isDone(); GeometryIter.next()) {
					MProgressWindow::setProgress(static_cast<float>(GeometryIter.index())/static_cast<float>(GeometryIter.count())*100);

					MObject comp = GeometryIter.currentItem(&stat);
					CheckError(stat, "---->> get Component failed!");
					//获取每个点的权重信息
					MDoubleArray weights;
					unsigned int infCount;
					stat = skinClusterFn.getWeights(skinPath, comp, weights, infCount);
					CheckError(stat, "---->>get weights failed!");
					if (infCount == 0) {
						stat = MS::kFailure;
						CheckError(stat, "---->>have no weights!");
					}
					//获取到权重数据之后开始对数据进行合并操作
					infnames.clear();
					for(unsigned int i=0;i<nInfs;++i) infnames.append(infObjs[i].partialPathName());
					for(MStringArray combineJoints : combineJointss){
						int combineJointsLen=combineJoints.length();
						if(combineJointsLen<2)continue;//合并骨骼至少2个,如果等于2就类似于转移权重的功能
						MString targetJoint=combineJoints[combineJointsLen-1];
						combineJoints.remove(combineJointsLen-1);
						double combWeight=0.0;
						for(MString combJnt : combineJoints){
							int combJntIndex=infnames.indexOf(combJnt);
							if(combJntIndex<0)continue;
							combWeight+=weights[combJntIndex];
							weights.set(0.0,combJntIndex);
						}
						int targetJointIndex=infnames.indexOf(targetJoint);
						if(targetJointIndex<0)weights.append(combWeight);
						else weights.set(weights[targetJointIndex]+combWeight,targetJointIndex);
					}
					//输出这些点的权重数据
					fprintf(file, "%d,", GeometryIter.index());
					for (auto& weight : weights) {
						fprintf(file, "%f,", weight);
					}
					fprintf(file, "\n");
				}
				MProgressWindow::endProgress();
			}
			
			displayInfo(currentDagPath.partialPathName() + "skincluster datas write successful:" + fileFullPathStr);
			fclose(file);
		}
		else { CheckError(MS::kFailure, currentDagPath.partialPathName() + "get skinCluster node failed!"); }
	}
	return MS::kSuccess;
}

MStatus ExportSkinClusterDatas::redoIt()
{
	clearResult();
	setResult((int)1);
	return MS::kSuccess;
}

MStatus ExportSkinClusterDatas::undoIt()
{
    MGlobal::displayInfo( "ExportSKinClusterDatas command undone!\n" );
	return MS::kSuccess;
}

void* ExportSkinClusterDatas::creator()
{
	return new ExportSkinClusterDatas();
}


bool ExportSkinClusterDatas::isUndoable() const
{
	return false;//不可撤销命令
}
