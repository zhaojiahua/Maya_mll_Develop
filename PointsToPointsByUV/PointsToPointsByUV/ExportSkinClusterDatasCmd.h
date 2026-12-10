#pragma once
#include <math.h>
#include <vector>
#include <maya/MPxCommand.h>
#include <maya/MStatus.h>
#include <maya/MSelectionList.h>
#include <maya/MItSelectionList.h>
#include <maya/MFnMesh.h>
#include <maya/MFnDagNode.h>
#include <maya/MPlug.h>
#include <maya/MPlugArray.h>
#include <maya/MDagPath.h>
#include <maya/MDagPathArray.h>
#include <maya/MPoint.h>
#include <maya/MPointArray.h>
#include <maya/MVectorArray.h>
#include <maya/MIntArray.h>
#include <maya/MDoubleArray.h>
#include <maya/MObjectArray.h>
#include <maya/MArgList.h>
#include <maya/MArgParser.h>
#include <maya/MSyntax.h>
#include <maya/MString.h>
#include <maya/MStringArray.h>
#include <maya/MItMeshPolygon.h>
#include <maya/MItDependencyNodes.h>
#include <maya/MItDependencyGraph.h>
#include <maya/MItGeometry.h>
#include <maya/MFnSkinCluster.h>
#include <maya/MFnSingleIndexedComponent.h>
#include <maya/MIOStream.h>
#include <maya/MProgressWindow.h>
#define CheckError(stat,msg)		\
			if(MS::kSuccess != stat) {	\
				displayError(msg);		\
				continue;						\
			}

//Maya的命令类
class ExportSkinClusterDatas : public MPxCommand
{
public:
	ExportSkinClusterDatas();
	virtual		~ExportSkinClusterDatas();

	//解析参数
	MStatus		GetDagPathSkinCluster(const MObject& inNode, MObject& skinObj);
	//解析参数
	MStatus		parseArgs(const MArgList& args);
	MStatus		doIt( const MArgList& args)override;
	MStatus		redoIt()override;
	MStatus		undoIt()override;
	bool		isUndoable() const override;

	static		void* creator();

private:
	// Store the data you will need to undo the command here
	MString filePath;//指定文件夹路径

	MStringArray orgCombJntsStr = MStringArray();
	std::vector<MStringArray> combineJointss;//二维列表,每一组的目标骨骼放在最后

};
