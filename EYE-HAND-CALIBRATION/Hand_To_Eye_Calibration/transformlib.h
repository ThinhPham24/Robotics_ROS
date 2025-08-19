#ifndef TRANSFORMLIB_H
#define  TRANSFORMLIB_H
#include "stdafx.h"
#include <time.h>
#include <opencv2/opencv.hpp>
#include <Eigen/Dense>
const double M_PI = 3.14159265359; 
using namespace Eigen;
using namespace cv;
using namespace std;

MatrixXd objectCoordinate(MatrixXd objCoor) {
	MatrixXd out(1, 6);
	Vector3d p1, p2, p3;
	p1 << objCoor(0, 0), objCoor(0, 1), objCoor(0, 2);
	p2 << objCoor(0, 3), objCoor(0, 4), objCoor(0, 5);
	p3 << objCoor(0, 6), objCoor(0, 7), objCoor(0, 8);
	Vector3d v1 = p2 - p1;
	Vector3d v2 = p3 - p1;
	v1 = v1 / v1.norm();
	v2 = v2 / v2.norm();

	Vector3d n = v1.cross(v2);

	n = n / n.norm();
	Vector3d t = v1;
	Vector3d bn = n.cross(t);
	float alpha = 0, gamma = 0;
	float beta = atan2(-bn(2), sqrt(bn(0) * bn(0) + bn(1) * bn(1))) * 180 / M_PI;
	if (beta == 90.0) {
		alpha = 0;
		gamma = atan2(n(2), n(0));
	}
	else if (beta == -90.0) {
		alpha = 0;
		gamma = atan2(-n(2), -n(0));
	}
	else {
		alpha = atan2(t(2), n(2));
		gamma = atan2(t(1), t(0));

	}
	alpha = alpha * 180 / M_PI;
	gamma = gamma * 180 / M_PI;
	out.row(0) << objCoor(0, 0), objCoor(0, 1), objCoor(0, 2), alpha, beta, gamma;
	return out;
}

Matrix4d euler2Rotation(MatrixXd pose) {
	double alpha = pose(0, 3) * M_PI / 180;
	double beta = pose(0, 4) * M_PI / 180;
	double gamma = pose(0, 5) * M_PI / 180;
	Matrix4d Rx = Matrix4d::Identity();
	Matrix4d Ry = Matrix4d::Identity();
	Matrix4d Rz = Matrix4d::Identity();
	Rx <<
		1, 0, 0, 0,
		0, cos(alpha), -sin(alpha), 0,
		0, sin(alpha), cos(alpha), 0,
		0, 0, 0, 1;

	Ry <<
		cos(beta), 0, sin(beta), 0,
		0, 1, 0, 0,
		-sin(beta), 0, cos(beta), 0,
		0, 0, 0, 1;

	Rz <<
		cos(gamma), -sin(gamma), 0, 0,
		sin(gamma), cos(gamma), 0, 0,
		0, 0, 1, 0,
		0, 0, 0, 1;
	Matrix4d T = Rz * Ry * Rx;
	T(0, 3) = pose(0, 0);
	T(1, 3) = pose(0, 1);
	T(2, 3) = pose(0, 2);
	return T;
}

Eigen::MatrixXd rotation2Euler(Eigen::Matrix4d matRot) {
	Eigen::MatrixXd eulerVal(1, 6);
	float beta = -asin(matRot(2, 0));
	float alpha = atan2(matRot(2, 1) / cos(beta), matRot(2, 2) / cos(beta));
	float gamma = atan2(matRot(1, 0) / cos(beta), matRot(0, 0) / cos(beta));
	eulerVal(3) = alpha * 180 / M_PI;
	eulerVal(4) = beta * 180 / M_PI;
	eulerVal(5) = gamma * 180 / M_PI;
	eulerVal(0) = matRot(0, 3);
	eulerVal(1) = matRot(1, 3);
	eulerVal(2) = matRot(2, 3);
	return eulerVal;
}

#endif