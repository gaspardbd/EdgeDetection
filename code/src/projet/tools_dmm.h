#pragma once

#include <Imagine/Images.h>
#include "../tree.h"
#include <iostream>
using namespace Imagine;
#include "tools.h"
#include <math.h>

double gradient_magnitude(Image<byte>& im, const Coords<2> p);
Image<byte> im_gradient_magnitude(Image<byte> im);
float H_c(float mu, Image<double>& hist);
std::vector< std::vector<LsPoint> > DMM_MCB(Image<byte>& u, double epsilon);
std::vector< std::vector<LsPoint> > DMM_MRB(Image<byte>& u, double epsilon, float s);
std::vector< std::vector<LsPoint> > DMM_MCRB(Image<byte>& u, double epsilon, float s);
