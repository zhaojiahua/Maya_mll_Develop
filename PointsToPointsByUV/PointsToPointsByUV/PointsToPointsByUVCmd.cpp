#include "PointsToPointsByUVCmd.h"
#include <maya/MGlobal.h>


//先选目标体再选本体
MStatus PointsToPointsByUV::doIt( const MArgList& arglist){
	MStatus stat = MS::kSuccess;
	//解析参数
	MSyntax syn = MSyntax();
	syn.addFlag("uv", "ByUV", MSyntax::kBoolean);
	MArgParser argp = MArgParser(syn, arglist);
	if (argp.isFlagSet("ByUV")) argp.getFlagArgument("ByUV", 0, isUVactive);
	MGlobal::getActiveSelectionList(selectObjs);
	selectObjs.getDagPath(0, dagpath1);
	selectObjs.getDagPath(1, dagpath2);
	return redoIt();
}

MStatus PointsToPointsByUV::redoIt()
{
	MString resultString="----->>";
	
	MFnMesh mfnMesh1(dagpath1);//1是目标体
	MFnMesh mfnMesh2(dagpath2);//2是本体(把1的形状传给2)

	mfnMesh1.getPoints(pointsArray1);
	mfnMesh2.getPoints(pointsArray2);

	if (isUVactive)	{
		MString uvSetname1 = mfnMesh1.currentUVSetName();
		MString uvSetname2 = mfnMesh2.currentUVSetName();
		
		MPointArray shapePointsArray;
		shapePointsArray.clear();
		for (unsigned i = 0; i < pointsArray2.length();i++)	{
			//先获取本体的UV值
			float2 tempUV;
			MStatus statu=mfnMesh2.getUVAtPoint(pointsArray2[i], tempUV, MSpace::kObject, &uvSetname2);
			if(statu != MS::kSuccess) MGlobal::displayWarning(MString("point getUVAtPoint failed - ")+i);
			int targetPolygonID;//用来存储polygonID
			//先根据UV值查找相应的polygonID
			statu=mfnMesh1.intersectFaceAtUV(tempUV, targetPolygonID, &uvSetname1);
			if(statu == MS::kSuccess){
				//然后根据UV值查找目标体对应的点
				MPoint tempPoint1;
				statu = mfnMesh1.getPointAtUV(targetPolygonID, tempPoint1, tempUV, MSpace::kObject, &uvSetname1, 0.1);
				if(statu == MS::kSuccess)	shapePointsArray.append(tempPoint1);
			}
			else{
				//如果 intersectFaceAtUV 失败了,说明这个uv点在mesh1 UV空间的外面,这时可以转而查找离这个UV点最近的mesh1的UV
				MIntArray closestuvids;
				statu = mfnMesh1.getClosestUVs(tempUV,closestuvids);
				if(closestuvids.length()>0){
					int closestuv=closestuvids[0];
					float cu,cv;
					statu=mfnMesh1.getUV(closestuv,cu,cv);
					if(statu == MS::kSuccess){
						MPoint tempPoint1;
						float2 temptempuv;
						temptempuv[0]=cu;temptempuv[1]=cv;
						statu=mfnMesh1.intersectFaceAtUV(temptempuv,targetPolygonID,&uvSetname1);
						if(statu == MS::kSuccess){
							statu=mfnMesh1.getPointAtUV(targetPolygonID,tempPoint1,temptempuv,MSpace::kObject,&uvSetname1,0.1);
							if(statu == MS::kSuccess) shapePointsArray.append(tempPoint1);
							else MGlobal::displayWarning(MString("point closestuv getPointAtUV failed - ")+i);
						}
						else MGlobal::displayWarning(MString("point closestuv intersectFaceAtUV failed - ")+i);
					}
					else MGlobal::displayWarning(MString("point closestuv getUV failed - ")+i);
				}
				else MGlobal::displayWarning(MString("point getClosestUVs failed - ")+i);
			}
		}
		if (shapePointsArray.length() == pointsArray2.length())	{
			//设置对应点的位置
			mfnMesh2.setPoints(shapePointsArray, MSpace::kObject);
			resultString = "PointsToPointsByUV execute successfully!!";
		}
		else{
			resultString=MString("PointsToPointsByUV execute failed! shapePointsArray.length() != pointsArray2.length()  ")+shapePointsArray.length()+" --- "+pointsArray2.length();
		}
	}
	else{
		if (pointsArray1.length() == pointsArray2.length()) {
			MStatus statu = mfnMesh2.setPoints(pointsArray1);
			if (statu == MS::kSuccess)resultString = "PointsToPoints execute successfully!!";
		}
		else {
			displayError("points of the selected Meshes not equal!");
			resultString="PointsToPointsByUV execute failed!";
		}
	}
	setResult(resultString);
	return MS::kSuccess;
}

MStatus PointsToPointsByUV::undoIt(){
	//MFnMesh mfnMesh1(dagpath1);//1是目标体
	MFnMesh mfnMesh2(dagpath2);//2是本体

	mfnMesh2.setPoints(pointsArray2);
	
    MGlobal::displayInfo( "PointsToPointsByUV command undone!\n" );

	return MS::kSuccess;
}

void* PointsToPointsByUV::creator(){
	return new PointsToPointsByUV();
}

MIntArray PointsToPointsByUV::GetPlolygonIDs(MDagPath inpath){
	MItMeshPolygon meshPolygonIt(inpath);
	MIntArray tempIntArray;
	for (meshPolygonIt.reset(); !meshPolygonIt.isDone(); meshPolygonIt.next())
	{
		tempIntArray.append(meshPolygonIt.index());
	}
	return tempIntArray;
}


PointsToPointsByUV::PointsToPointsByUV(){}

PointsToPointsByUV::~PointsToPointsByUV(){}

bool PointsToPointsByUV::isUndoable() const
{
	return true;
}
