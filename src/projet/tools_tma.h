#pragma once

#include <Imagine/Images.h>
#include "../tree.h"
#include <iostream>
using namespace Imagine;
#include "tools.h"
#include <math.h>

float TMA_NFA(double l, int K, Image<double>& hist, int Nll, std::vector<float> muK);
std::vector< std::vector<LsPoint> > TMA(Image<byte> u, double epsilon, LsTree tree, int K);
