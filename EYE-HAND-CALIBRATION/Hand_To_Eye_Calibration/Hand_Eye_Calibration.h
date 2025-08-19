#ifndef HAND_EYE_CALIBRATION_H
#define HAND_EYE_CALIBRATION_H

#include "stdafx.h"
#include <iostream>
#include <conio.h>
#include <cmath>
#include <fstream>
#include <Eigen/Dense>
#include <vector>
#include <algorithm>
#include <random>

#include "rtwtypes.h"
#include <cstddef>
#include <cstdlib>
#include "rt_nonfinite.h"
#include "solveAXYB.h"
#include "solveAXYB_terminate.h"
#include "transformlib.h"

using namespace std;
using namespace Eigen;

extern void getData(MatrixXd& robot2gripEul, MatrixXd& camera2objectEul, string robotFile, string cameraFile, int numPose, bool isCheckerBoardPosition = false);
extern Matrix4d invSE3(const Matrix4d& T);
extern void dataTransfer(MatrixXd robot2gripEul, MatrixXd camera2objectEul, MatrixXd& robot2gripRot, MatrixXd& camera2objectRot);
extern coder::array<double, 3U> to1DArray(MatrixXd src, int numPose);
extern Matrix4d toEigen(double src[16]);
extern void shuffleData(MatrixXd robot2gripRot, MatrixXd camera2objectRot, MatrixXd& robot2gripRotShuf, MatrixXd& camera2objectRotShuf);
//extern Matrix4d handEyeAnalysis1(Matrix4d C2Gs[], MatrixXd robot2gripEul, MatrixXd camera2objectEul, int numExp);
extern int handEyeAnalysis(Matrix4d E2Os[], Matrix4d C2Bs[], MatrixXd robot2gripEul, MatrixXd camera2objectEul, int numExp);
extern void saveHandEye(Matrix4d handEye, string savePath);
extern void splitData(MatrixXd robot2gripRotShuf, MatrixXd camera2objectRotShuf, MatrixXd& robot2gripRotSplit, MatrixXd& camera2objectRotSplit, int dataLength);
extern MatrixXi randomVal(int numPose, int numExp, int minVal = 10);
extern void checkData(Matrix4d E2O, Matrix4d C2B, MatrixXd robot2gripEul, MatrixXd camera2objectEul, double maxError = 2);
extern int main(int, char**);

#endif