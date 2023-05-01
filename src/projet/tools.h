#pragma once

#include <Imagine/Images.h>
#include "../tree.h"
#include <iostream>
using namespace Imagine;
#include "tools.h"
#include <math.h>

float H_c(Image<byte> im, float mu); //slow H
void init_H(Image<byte> im, std::vector<float>& v);
float lower_bound(const std::vector<float>& v, float value);
float new_lower_bound(const std::vector<float>& v, float value);
float card(const std::vector<float> &v, float value);
float H_c(std::vector<float> v, float mu, float card_min_grad);
float min_grad(Image<byte> im);
float min_grad(Image<byte> im, std::vector<LsPoint> courbe);
float nfac(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& v, float card_min_grad);
LsPoint operator-(LsPoint a, LsPoint b);
float norme2(LsPoint a);
double gammln(double xx);
double betacf(float a, float b, float x);
double betai(float x, float a, float b);
double b_tilde(float n, float k, float p);
float nfak(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& v, float K, float card_min_grad);
float fast_nfak(const std::vector<LsPoint>& contour, int Nll, const std::vector<float>& v, const std::vector<float>& mu, float K, float card_min_grad);
float rs(const std::vector<LsPoint>& contour, float s, LsPoint x, int i);
void init_Hs(Image<byte> im, std::vector<float>& v, LsTree tree, int s);
void init_Hs(Image<byte> im, std::vector<float>& v, int s);
float H_s(std::vector<float> w, float r, float card_min_rs);
float NFA_R(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& w, float s, float card_min_rs);
float NFA_CR(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& v, const std::vector<float>& w, float s, float card_min_grad, float card_min_rs);
