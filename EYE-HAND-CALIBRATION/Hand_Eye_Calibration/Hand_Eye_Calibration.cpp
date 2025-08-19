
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

int numPose = 20; // number of data sets
const int numExp = 500; // number of experiments (for data shuffer)
int minVal = 15; //(recomentdation) minVal >=10
int alpha = 2; //(recomentdation) alpha 2
int method = 1; //(recomentdation) method 1
bool isCheckerBoardPosition = true;

string robotFile = "../Calibration_Data/robot-pose.txt";
//string cameraFile = "../Calibration_Data/camera-pose.txt"; // isCheckerBoardPosition = false
string cameraFile = "../Calibration_Data/checkerboard_position.txt";
string saveFile = "../Calibration_Data/hand_eye.txt";


int main(int, char**)
{
	coder::array<double, 3U> A;
	coder::array<double, 3U> B;
	double X_data[16];
	double Y_data[16];
	int X_size[2];
	int Y_size[2];
	getData(robot2gripEul, camera2objectEul, robotFile, cameraFile, numPose, isCheckerBoardPosition);
	cout << "robot2gripEul" <<endl << robot2gripEul <<endl;
	cout << "camera2objectEul" << endl << camera2objectEul << endl;
	dataTransfer(robot2gripEul, camera2objectEul, robot2gripRot, camera2objectRot);
	Matrix4d C2Gs[numExp];
	Matrix4d B2Os[numExp];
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
		C2Gs[i] = toEigen(Y_data);
		B2Os[i] = toEigen(X_data);
	}
	Matrix4d handEye = handEyeAnalysis(C2Gs, robot2gripEul, camera2objectEul, numExp);
	checkDta(handEye, robot2gripEul, camera2objectEul);
	saveHandEye(handEye, saveFile);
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
		Matrix4d rRot = invSE3(euler2Rotation(robot2gripEul.row(i)));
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

Matrix4d handEyeAnalysis(Matrix4d C2Gs[], MatrixXd robot2gripEul, MatrixXd camera2objectEul, int numExp) {
	Matrix4d handEye = Matrix4d::Identity();
	MatrixXd meanVal(numExp, 3);
	MatrixXd errorVal(numExp, 3);
	MatrixXd errorXYZ(numExp, 1);
	for (int i = 0; i < numExp; i++) {
		MatrixXd targetPs(1, 3);
		targetPs.conservativeResize(robot2gripEul.rows(), 3);
		for (int j = 0; j < robot2gripEul.rows(); j++) {
			Matrix4d B2G = euler2Rotation(robot2gripEul.row(j));
			Matrix4d C2O = euler2Rotation(camera2objectEul.row(j));
			Matrix4d C2G = C2Gs[i];
			if (C2G.array().isNaN().any()) {
				C2G = Matrix4d::Identity();
			}
			Matrix4d B2O = B2G * C2G * C2O;
			targetPs.row(j) << B2O(0, 3), B2O(1, 3), B2O(2, 3);
		}
		VectorXd mean = targetPs.colwise().mean();
		VectorXd maxError = (targetPs.rowwise() - mean.transpose()).cwiseAbs().colwise().maxCoeff();
		
		
		meanVal.row(i) << mean.transpose();
		errorVal.row(i) << maxError.transpose();
		errorXYZ.row(i) << maxError.colwise().sum().cwiseAbs();
		//cout << "targetPs.rowwise() - mean.transpose(): " << endl << targetPs.rowwise() - mean.transpose() << endl << endl;
	}
	

	int minIndex = 0;
	
	errorXYZ.col(0).minCoeff(&minIndex);
	cout << "errorXYZ: " << endl << errorXYZ << endl << endl;
	
	handEye = C2Gs[minIndex];
	cout << "Hand-eye matrix: " << endl << handEye << endl << endl;
	cout << "Average origin position of the checkerboard: " <<endl<< meanVal.row(minIndex) << endl << endl;
	cout << "Estimation max error in XYZ-axis: " << endl << errorVal.row(minIndex) << endl << endl;
	return handEye;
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
void checkDta(Matrix4d handEye, MatrixXd robot2gripEul, MatrixXd camera2objectEul) {
	MatrixXd targetPs(robot2gripEul.rows(), 3);
	for (int j = 0; j < robot2gripEul.rows(); j++) {
		Matrix4d B2G = euler2Rotation(robot2gripEul.row(j));
		Matrix4d C2O = euler2Rotation(camera2objectEul.row(j));
		Matrix4d C2G = handEye;
		if (C2G.array().isNaN().any()) {
			C2G = Matrix4d::Identity();
		}
		Matrix4d B2O = B2G * C2G * C2O;
		targetPs.row(j) << B2O(0, 3), B2O(1, 3), B2O(2, 3);
	}
	VectorXd mean = targetPs.colwise().mean();
	MatrixXd checkError(robot2gripEul.rows(), 3);
	cout << "Data checking...." << endl;
	for (int j = 0; j < robot2gripEul.rows(); j++) {
		checkError.row(j) = (targetPs.row(j) - mean.transpose()).cwiseAbs();
		cout << j << ": " << checkError.row(j) << endl;
	}
}