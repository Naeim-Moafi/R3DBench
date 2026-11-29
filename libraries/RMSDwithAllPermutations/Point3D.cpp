/*
 * Point3D.cpp
 *
 *  Created on: 2009-11-03
 *      Author: Konrad Tomala
 *		Michal Boniecki
 */

#include "Point3D.h"
#include <math.h>

Point3D::Point3D() {
}

Point3D::Point3D(double x, double y, double z) {

	this->x = x;
	this->y = y;
	this->z = z;
}

Point3D::~Point3D() {
}

Point3D::Point3D(const Point3D &p) {
	x = p.x;
	y = p.y;
	z = p.z;
}

Point3D& Point3D::operator=(const Point3D &p) {
	x = p.x;
	y = p.y;
	z = p.z;
	return (*this);
}

Point3D Point3D::operator+(const Point3D &p) {
	Point3D pkt = (*this);

	pkt.x += p.x;
	pkt.y += p.y;
	pkt.z += p.z;
	return pkt;
}

Point3D Point3D::operator-(const Point3D &p) {
	Point3D pkt = (*this);

	pkt.x -= p.x;
	pkt.y -= p.y;
	pkt.z -= p.z;
	return pkt;
}

Point3D Point3D::operator/(double d) {

	Point3D p;

	p.x = (*this).x / d;
	p.y = (*this).y / d;
	p.z = (*this).z / d;
	return p;
}

Point3D Point3D::operator*(double m) {

	Point3D p;

	p.x = (*this).x * m;
	p.y = (*this).y * m;
	p.z = (*this).z * m;
	return p;
}
/*
Point3D Point3D::crossProduct(const Point3D &p2) {

	Point3D p;

	p.x = (y * p2.z) - (z * p2.y);
	p.y = (z * p2.x) - (x * p2.z);
	p.z = (x * p2.y) - (y * p2.x);

	return p;
}
*/
/*
Point3D Point3D::multiplyMatrixBy(const Point3D& row1, const Point3D& row2, const Point3D& row3){ //multiply matrix given by 3 rows by this vector

	Point3D result;
	
	result.x = dotProduct(row1);
	result.y = dotProduct(row2);
	result.z = dotProduct(row3);

	return result;
}
*/
/*
double Point3D::dotProduct(const Point3D &p2) {
	return (x * p2.x + y * p2.y + z * p2.z);
}
*/
/*
double Point3D::length() {
	return sqrt(x * x + y * y + z * z);
}

double Point3D::lengthSquare() {
	return (x * x + y * y + z * z);
}
*/
/*
void Point3D::normalize(){
	double mult = 1.0/length();
	x *= mult;
	y *= mult;
	z *= mult;
}

double Point3D::distance(const Point3D &p2) {
	double x3, y3, z3;

	x3 = x - p2.x;
	y3 = y - p2.y;
	z3 = z - p2.z;

	return sqrt(x3 * x3 + y3 * y3 + z3 * z3);
}

double Point3D::distanceSqr(const Point3D &p2){
	double x3, y3, z3;

	x3 = x - p2.x;
	y3 = y - p2.y;
	z3 = z - p2.z;

	return (x3 * x3 + y3 * y3 + z3 * z3);
}
*/
/*
double Point3D::flatAngle(Point3D &p2) {
	double pom = dotProduct(p2) / (length() * p2.length());

	if (pom < -1.0) return M_PI;
	else {
		if (pom > 1.0) return 0.0;
		else
		{
			return arccos(pom);
//			return acos(pom);  //regular version of arcus cosinus is employed, because of REMC implementation (avoiding function initRemoteFunctions())
		}
	}
}
*/

double Point3D::anglePrecise(Point3D &p2) {

	double tmp = dotProduct(p2) / (length() * p2.length());

	if (tmp < -1.0) return M_PI; //why so many conditions ?
	else {
		if (tmp > 1.0) return 0.0;
		else{
		    return acos(tmp);
		}
	}
}
/*
double Point3D::torsionalAngle(const Point3D &p2, const Point3D &p3, const Point3D &p4) {

	Point3D v1, v2, v3, vn1, vn2;
	double angleTors;

	v1.x = p2.x - x;
	v1.y = p2.y - y;
	v1.z = p2.z - z;

	v2.x = p3.x - p2.x;
	v2.y = p3.y - p2.y;
	v2.z = p3.z - p2.z;

	v3.x = p4.x - p3.x;
	v3.y = p4.y - p3.y;
	v3.z = p4.z - p3.z;

	vn1 = v1.crossProduct(v2);
	vn2 = v2.crossProduct(v3);

	angleTors = vn1.flatAngle(vn2);

	if (vn1.dotProduct(v3) < 0)
		angleTors = 2 * M_PI - angleTors;

	return angleTors;

}
*/
void Point3D::change_distance_symmetric(Point3D &p2, double target_distance){

    Point3D mid_point;
    double curr_distance, ratio;
    
    mid_point = (*this + p2)*0.5; //dividing by 2.0, mid_point is now between this and p2 points    
    
    curr_distance = distance(p2);
    
    ratio = target_distance/curr_distance;
    
    *this = mid_point + (*this - mid_point)*ratio;
    p2    = mid_point + (p2    - mid_point)*ratio;

#ifdef TESTING
    curr_distance = distance(p2);
    if(curr_distance > target_distance + 0.001 || curr_distance < target_distance - 0.001){
	fprintf(stderr,"function void Point3D::change_distance_symmetric(Point3D &p2, double) works improperly\n");
	exit(EXIT_FAILURE);
    }
#endif
}

void Point3D::change_distance_asymmetric(const Point3D &p2, double target_distance){

    Point3D tmp_p2;
    double curr_distance, ratio;

    tmp_p2 = p2;
    
    curr_distance = distance(p2);
    
    ratio = target_distance/curr_distance;
    
    *this = tmp_p2 + (*this - tmp_p2)*ratio;
    
#ifdef TESTING
    curr_distance = distance(p2);
    if(curr_distance > target_distance + 0.001 || curr_distance < target_distance - 0.001){
	fprintf(stderr,"function void Point3D::change_distance_asymmetric(const Point3D &p2, double) works improperly\n");
	exit(EXIT_FAILURE);
    }
#endif
}
