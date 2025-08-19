
#include "Hand_Eye_Calibration.h"
#include "rt_nonfinite.h"
#include "solveAXYB.h"
#include "solveAXYB_terminate.h"
#include "coder_array.h"

using namespace std;
using namespace Eigen;
using namespace coder;


MatrixXd robot2gripEul(1, 1);
MatrixXd camera2objectEul(1, 1);
MatrixXd robot2gripRot(1, 1);
MatrixXd camera2objectRot(1, 1);

int numPose = 17	; // number of data sets
const int numExp = 500; // number of experiments (for data shuffer)
int minVal = 14; //(recomentdation) minVal >=10
int alpha = 2; //(recomentdation) alpha 2
int method = 1; //(recomentdation) method 1
bool isCheckerBoardPosition = true;

string robotFile = "../Calibration_Data_Sticking_JUL2/robot_data.txt";
//string cameraFile = "../Calibration_Data/camera-pose.txt"; // isCheckerBoardPosition = false
string cameraFile = "../Calibration_Data_Sticking_JUL2/checkerboard_100.txt";
string saveFile = "../Calibration_Data_Sticking_JUL2/hand_eye_100.txt";


int main(int, char**)
{
	coder::array<double, 3U> A;
	coder::array<double, 3U> B;
	double X_data[16];
	double Y_data[16];
	int X_size[2];
	int Y_size[2];
	getData(robot2gripEul, camera2objectEul, robotFile, cameraFile, numPose, isCheckerBoardPosition);
	dataTransfer(robot2gripEul, camera2objectEul, robot2gripRot, camera2objectRot);

	Matrix4d C2Bs[numExp];
	Matrix4d E2Os[numExp];
	MatrixXi numLength = randomVal(numPose, numExp, minVal);
	cout << "Number of experiments: " << numExp << endl << endl;
	for (int i = 0; i < numExp; i++) {
		MatrixXd robot2gripRotShuf(1, 1);
		MatrixXd camera2objectRotShuf(1, 1);
		MatrixXd robot2gripRotSplit(1, 1);
		MatrixXd camera2objectRotSplit(1, 1);

		shuffleData(robot2gripRot, camera2objectRot, robot2gripRotShuf, camera2objectRotShuf);
		splitData(robot2gripRotShuf, camera2objectRotShuf, robot2gripRotSplit, camera2objectRotSplit, numLength(i, 0));
		A = to1DArray(robot2gripRotSplit, numPose);
		B = to1DArray(camera2objectRotSplit, numPose);
		solveAXYB(A, B, alpha, method, X_data, X_size, Y_data, Y_size);
		C2Bs[i] = toEigen(Y_data);
		E2Os[i] = toEigen(X_data);
		/*cout << "#############################################################################################" <<  endl ;
		cout << "C2Bs " << i << endl << C2Bs[i] << endl;
		cout << "E2Os " << i << endl << E2Os[i] << endl;*/
	}

	int minIndex = handEyeAnalysis(E2Os, C2Bs, robot2gripEul, camera2objectEul, numExp);
	checkData(E2Os[minIndex], C2Bs[minIndex], robot2gripEul, camera2objectEul,1.5);
	//checkData(handEye, robot2gripEul, camera2objectEul);
	saveHandEye(C2Bs[minIndex], saveFile);
	return 0;
}




void getData(MatrixXd& robot2gripEul, MatrixXd& camera2objectEul, string robotFile, string cameraFile, int numPose, bool isCheckerBoardPosition) {
	robot2gripEul.conservativeResize(numPose, 6);
	camera2objectEul.conservativeResize(numPose, 6);
	ifstream robotPose(robotFile);
	ifstream cameraPose(cameraFile);
	
	for (int i = 0; i < numPose; i++) {
		for (int j = 0; j < 6; j++) {
			robotPose >> robot2gripEul(i, j);
		}
	}
	if (!isCheckerBoardPosition) {
		for (int i = 0; i < numPose; i++) {
			for (int j = 0; j < 6; j++) {
				cameraPose >> camera2objectEul(i, j);
			}
		}
	}
	else {
		MatrixXd camera2objectPos(numPose, 9);
		for (int i = 0; i < numPose; i++) {
			for (int j = 0; j < 9; j++) {
				cameraPose >> camera2objectPos(i, j);
			}
		}
		for (int i = 0; i < numPose; i++) {
			camera2objectEul.row(i) << objectCoordinate(camera2objectPos.row(i));
		}
	}
	robotPose.close();
	cameraPose.close();
}

Matrix4d invSE3(const Matrix4d& T) {
	Matrix4d invT = Matrix4d::Identity();

	invT.block<3, 3>(0, 0) = T.block<3, 3>(0, 0).transpose();
	invT.block<3, 1>(0, 3) = -invT.block<3, 3>(0, 0) * T.block<3, 1>(0, 3);

	return invT;
}

void dataTransfer(MatrixXd robot2gripEul, MatrixXd camera2objectEul, MatrixXd& robot2gripRot, MatrixXd& camera2objectRot) {
	robot2gripRot.conservativeResize(robot2gripEul.rows(), 16);
	camera2objectRot.conservativeResize(camera2objectEul.rows(), 16);
	for (int i = 0; i < robot2gripEul.rows(); i++) {
		//Matrix4d rRot = invSE3(euler2Rotation(robot2gripEul.row(i)));
		Matrix4d rRot = euler2Rotation(robot2gripEul.row(i));
		Matrix4d cRot = euler2Rotation(camera2objectEul.row(i));

		robot2gripRot.row(i) << rRot(0, 0), rRot(1, 0), rRot(2, 0), rRot(3, 0),
			rRot(0, 1), rRot(1, 1), rRot(2, 1), rRot(3, 1),
			rRot(0, 2), rRot(1, 2), rRot(2, 2), rRot(3, 2),
			rRot(0, 3), rRot(1, 3), rRot(2, 3), rRot(3, 3);
		camera2objectRot.row(i) << cRot(0, 0), cRot(1, 0), cRot(2, 0), cRot(3, 0),
			cRot(0, 1), cRot(1, 1), cRot(2, 1), cRot(3, 1),
			cRot(0, 2), cRot(1, 2), cRot(2, 2), cRot(3, 2),
			cRot(0, 3), cRot(1, 3), cRot(2, 3), cRot(3, 3);
	}
}

static coder::array<double, 3U> to1DArray(MatrixXd src, int numPose) {
	coder::array<double, 3U> dst;
	dst.set_size(4, 4, numPose);
	for (int i = 0; i < src.rows(); i++) {
		for (int j = 0; j < 16; j++) {
			dst[(i * 16) + j] = src(i, j);
		}
	}
	return dst;
}

Matrix4d toEigen(double src[16]) {
	Matrix4d dst = Matrix4d::Identity();
	dst << src[0], src[4], src[8], src[12],
		src[1], src[5], src[9], src[13],
		src[2], src[6], src[10], src[14],
		src[3], src[7], src[11], src[15];
	return dst;
}

void shuffleData(MatrixXd robot2gripRot, MatrixXd camera2objectRot, MatrixXd& robot2gripRotShuf, MatrixXd& camera2objectRotShuf) {
	int n = robot2gripRot.rows();
	robot2gripRotShuf.conservativeResize(n, 16);
	camera2objectRotShuf.conservativeResize(n, 16);
	vector<int> idx(n);
	for (int i = 0; i < n; ++i) {
		idx[i] = i;
	}
	random_device rd;
	mt19937 g(rd());
	shuffle(idx.begin(), idx.end(), g);
	
	for (int i = 0; i < n; ++i) {
		robot2gripRotShuf.row(i) << robot2gripRot.row(idx[i]);
		camera2objectRotShuf.row(i) << camera2objectRot.row(idx[i]);
	}
}
int handEyeAnalysis(Matrix4d E2Os[],Matrix4d C2Bs[], MatrixXd robot2gripEul, MatrixXd camera2objectEul, int numExp) {
	Matrix4d handEye = Matrix4d::Identity();
	VectorXd erroDists(numExp);
	for (int i = 0; i < numExp; i++) {
		MatrixXd targetPs_Robot(robot2gripEul.rows(), 3);
		MatrixXd targetPs_Camera(robot2gripEul.rows(), 3);
		MatrixXd errorVals(robot2gripEul.rows(), 1);
		for (int j = 0; j < robot2gripEul.rows(); j++) {
			Matrix4d B2E = euler2Rotation(robot2gripEul.row(j));
			Matrix4d C2O = euler2Rotation(camera2objectEul.row(j));
			Matrix4d E2O = E2Os[i];
			Matrix4d C2B = C2Bs[i];
			if (C2B.array().isNaN().any()) {
				C2B = Matrix4d::Identity();
			}
			if (E2O.array().isNaN().any()) {
				E2O = Matrix4d::Identity();
			}
			Matrix4d B2O_Robot = C2B * C2O;
			Matrix4d B2O_Camera = B2E * E2O;
			
			targetPs_Robot.row(j) << B2O_Robot(0, 3), B2O_Robot(1, 3), B2O_Robot(2, 3);
			targetPs_Camera.row(j) << B2O_Camera(0, 3), B2O_Camera(1, 3), B2O_Camera(2, 3);
			errorVals.row(j) << (targetPs_Robot.row(j) - targetPs_Camera.row(j)).norm();
			
		}
		//cout << "errorVals: " << errorVals << endl << endl;
		erroDists.row(i) << errorVals.cwiseAbs().maxCoeff();
		//cout << "erroDists.row(i): " << erroDists.row(i) << endl << endl;
	}
	
	int minIndex = 0;
	double errorDist = erroDists.minCoeff(&minIndex);
	handEye = C2Bs[minIndex];

	cout << "Eye to hand transformation matrix:" << endl << handEye << endl << endl;
	cout << "Checkerboard transformation matrix:" << endl << E2Os[minIndex] << endl << endl;
	cout << "Estimation max distance error: " << errorDist << endl << endl;

	//checkData(handEye, robot2gripEul, camera2objectEul);
	
	return minIndex;

}

void saveHandEye(Matrix4d handEye, string savePath) {
	ofstream txtFile(savePath);
	txtFile << handEye;
	txtFile.close();
}

void splitData(MatrixXd robot2gripRotShuf, MatrixXd camera2objectRotShuf, MatrixXd& robot2gripRotSplit, MatrixXd& camera2objectRotSplit, int dataLength) {
	robot2gripRotSplit.conservativeResize(dataLength, 16);
	camera2objectRotSplit.conservativeResize(dataLength, 16);
	for (int i = 0; i < dataLength; i++) {
		robot2gripRotSplit.row(i) << robot2gripRotShuf.row(i);
		camera2objectRotSplit.row(i) << camera2objectRotShuf.row(i);

	}
}

MatrixXi randomVal(int numPose,int numExp, int minVal) {
	MatrixXi numLength(numExp, 1);

	if ((numPose < minVal)) {
		minVal = numPose;
	}
	for (int i = 0; i < numExp; ++i) {
		random_device rd;
		mt19937 mt(rd());
		uniform_int_distribution<int> dist(minVal, numPose);
		
		numLength.row(i) << dist(mt);
	}
	return numLength;
}

void checkData(Matrix4d E2O, Matrix4d C2B, MatrixXd robot2gripEul, MatrixXd camera2objectEul, double maxError) {
	MatrixXd targetPs(robot2gripEul.rows(), 3);
	MatrixXd targetPs_Robot(robot2gripEul.rows(), 3);
	MatrixXd targetPs_Camera(robot2gripEul.rows(), 3);
	MatrixXd errorVals(robot2gripEul.rows(), 1);

	MatrixXd robot2gripEul_(1, 6);
	MatrixXd camera2objectEul_(1, 6);
	int count = 0;
	for (int j = 0; j < robot2gripEul.rows(); j++) {

		Matrix4d B2E = euler2Rotation(robot2gripEul.row(j));
		Matrix4d C2O = euler2Rotation(camera2objectEul.row(j));


		if (C2B.array().isNaN().any()) {
			C2B = Matrix4d::Identity();
		}
		if (E2O.array().isNaN().any()) {
			E2O = Matrix4d::Identity();
		}
		Matrix4d B2O_Robot = C2B * C2O;
		Matrix4d B2O_Camera = B2E * E2O;
		targetPs_Robot.row(j) << B2O_Robot(0, 3), B2O_Robot(1, 3), B2O_Robot(2, 3);
		targetPs_Camera.row(j) << B2O_Camera(0, 3), B2O_Camera(1, 3), B2O_Camera(2, 3);
		errorVals.row(j) << (targetPs_Robot.row(j) - targetPs_Camera.row(j)).norm();
		if (errorVals(j) < maxError) {
			count++;
			robot2gripEul_.conservativeResize(count, 6);
			camera2objectEul_.conservativeResize(count, 6);
			robot2gripEul_.row(count - 1) << robot2gripEul.row(j);
			camera2objectEul_.row(count - 1) << camera2objectEul.row(j);

		}

	}
	cout << "errorVals: " << endl << errorVals << endl << endl;
	

}

