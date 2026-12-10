#include "PointsToPointsByUVCmd.h"
#include <maya/MFnPlugin.h>

MStatus initializePlugin(MObject obj){
	MStatus   status;
	MFnPlugin plugin(obj, "ZhaoJiahua", "2022", "Any");

	status = plugin.registerCommand("PointsToPointsByUV", PointsToPointsByUV::creator);
	if (!status) {
		status.perror("registerCommand");
		return status;
	}

	return status;
}

MStatus uninitializePlugin(MObject obj){
	MStatus   status;
	MFnPlugin plugin(obj);

	status = plugin.deregisterCommand("PointsToPointsByUV");
	if (!status) {
		status.perror("deregisterCommand");
		return status;
	}

	return status;
}
