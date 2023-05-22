/**
 * SPDX-License-Identifier: MPL-2.0+
 * @file main.cpp
 * @brief Tree extraction and visual exploration, requiring Imagine library.
 * @author Pascal Monasse <monasse@imagine.enpc.fr>
 *
 * Copyright (c) 2018 Pascal Monasse
 * All rights reserved.
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the Mozilla Public License as
 * published by the Mozilla Foundation, either version 2.0 of the
 * License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * Mozilla Public License for more details.
 *
 * You should have received a copy of the Mozilla Public License
 * along with this program. If not, see <https://www.mozilla.org/en-US/MPL/2.0/>
 */

#include <Imagine/Images.h>
#include "../tree.h"
#include <iostream>
#include "tools.h"
using namespace Imagine;


double gradient_magnitude(Image<byte>& im, const Coords<2> p){
    FVector<float, 2> grad = gradient(im, p);
    return pow(pow(grad.x(), 2) + pow(grad.y(), 2), 1.0/2.0);
}

Image<byte> im_gradient_magnitude(Image<byte> im){
    Image<float> im_grad(im.width(), im.height());
    FVector<float, 2> grad;
    for(int x=0; x<im.width(); x++){
        for(int y=0; y<im.height(); y++){
            im_grad({x, y}) = byte(gradient_magnitude(im, {x, y}));
        }
    }
    return im_grad;
}

Image<double> cumsum(Image<double> hist){
    double cumsum = 0;
    for(int i=0; i<100; i++){
        cumsum += hist(0, i);
        hist(0, i) = cumsum;
    }
    return hist;
}

float new_H_c(float mu, Image<double>& hist){
    return ( hist({0, 360}) - hist({0, (int)mu}) )/ ( hist({0, 360}) - hist({0, 0}) );
}

float H_s(float r, Image<double>& hist){
    return ( hist({0, 99}) - hist({0, std::min(99, (int)(r*100))}) )/ ( hist({0, 99}) - hist({0, 0}) );
}

double nfak(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, float K, Image<double>& hist){
    int   n   = contour.size(); //taille tableau=longueur chemin
    int   l   = n;

    std::vector<double> mu;

    FVector<double, 2> grad;
    int x, y;
    for(int i=0; i<l; i++){
        x = contour[i].x;
        y = contour[i].y;
        if(x < im.width() and y < im.height()){
            grad = gradient(im, {x, y});
        }else{
            grad = {0.0, 0.0};
        }
        mu.push_back(sqrt(pow(grad.x(), 2)+pow(grad.y(), 2)));
    }
    std::sort(mu.begin(), mu.end());

    double min_b = +INFINITY;
    double temp_b;
    for(int k=0; k<K and k<n; k++){
        temp_b = b_tilde(l/2, l/2 - k*l/(2*n), new_H_c(mu[k], hist));
        if(temp_b < min_b){
            min_b = temp_b;
        }
    }
    return Nll*K*min_b;
}

void TMA(Image<byte> u, double epsilon, int K, bool display){
    LsTree tree(u.data(), u.width(), u.height());
    std::cout << "TMA-MCB en cours" << std::endl;
    std::cout << "Shapes: " << tree.iNbShapes << std::endl;

    Image<float> u_gradient_magnitude;
    u_gradient_magnitude = im_gradient_magnitude(u);

    // Compute the tail histogram of the gradient magnitude
    Image<double> hist(1, 361);
    hist.fill(0);
    for (int x = 0; x < u.width(); x++) {
        for (int y = 0; y < u.height(); y++) {
            int bin = (int)u_gradient_magnitude({x, y});
            hist(0, bin)++;
        }
    }
    float cumul = 0;
    for(int i=0; i<361; i++){
        cumul += hist({0, i});
        hist(0, i) = cumul;
    }

    std::vector<LsShape> meaningful_shapes;

    for(int i=0; i<tree.iNbShapes; i++){
        double my_nfak = nfak(tree.shapes[i].contour, tree.iNbShapes, u, K, hist);
        if(my_nfak<epsilon and my_nfak>0){ //meaningful curve
            LsShape s = tree.shapes[i];
            meaningful_shapes.push_back(tree.shapes[i]);
            std::cout<<i<<" "<<my_nfak<<std::endl;

            if(display){
                Color col = (s.type==LsShape::INF) ? BLACK : BLACK;
                std::vector<LsPoint>::iterator it, end=s.contour.end();
                for(it=s.contour.begin(); it!=end; ++it)
                    drawPoint(it->x, it->y, col);
                noRefreshEnd();
            }
        }
    }
    std::cout<<meaningful_shapes.size()<<std::endl;
}

double nfakcr(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, float K_c, float K_s, float s, Image<double>& hist_c, Image<double>& hist_s){
    int   n   = contour.size(); //taille tableau=longueur chemin
    int   l   = n;

    std::vector<double> mu;
    FVector<double, 2> grad;
    int x, y;
    for(int i=0; i<l; i++){
        x = contour[i].x;
        y = contour[i].y;
        if(x < im.width() and y < im.height()){
            grad = gradient(im, {x, y});
        }else{
            grad = {0.0, 0.0};
        }
        mu.push_back(sqrt(pow(grad.x(), 2)+pow(grad.y(), 2)));
    }
    std::sort(mu.begin(), mu.end());

    std::vector<double> pho;
    double r;
    for(int i=0; i<l; i++){
        x = contour[i].x;
        y = contour[i].y;
        if(x < im.width() and y < im.height()){
            r = rs(contour, s, contour[i], i);
        }else{
            r = 2;
        }
        pho.push_back(r);
    }
    std::sort(pho.begin(), pho.end());

    double min_b_c = +INFINITY;
    double temp_b_c;
    for(int k=0; k<K_c and k<n; k++){
        temp_b_c = b_tilde(l/2, l/2 - k*l/(2*n), new_H_c(mu[k], hist_c));
        if(temp_b_c < min_b_c){
            min_b_c = temp_b_c;
        }
    }
    double min_b_s = +INFINITY;
    double temp_b_s;
    for(int k=0; k<K_s and k<n; k++){
        temp_b_s = b_tilde(l/(2*s), l/(2*s) - k*l/(2*n*s), H_s(pho[k], hist_s));
        if(temp_b_s < min_b_s){
            min_b_s = temp_b_s;
        }
    }

    return Nll*K_c*K_s*pow(std::max(min_b_c, min_b_s), 2);
}

void TMA_MCRB(Image<byte> u, double epsilon, int Kc, int Ks, float s, bool display){
    LsTree tree(u.data(), u.width(), u.height());
    std::cout << "TMA-MCB en cours" << std::endl;
    std::cout << "Shapes: " << tree.iNbShapes << std::endl;

    Image<float> u_gradient_magnitude;
    u_gradient_magnitude = im_gradient_magnitude(u);

    // Compute the tail histogram of the gradient magnitude
    Image<double> hist_grad(1, 361);
    hist_grad.fill(0);
    for (int x = 0; x < u.width(); x++) {
        for (int y = 0; y < u.height(); y++) {
            int bin = (int)u_gradient_magnitude({x, y});
            hist_grad(0, bin)++;
        }
    }
    float cumul = 0;
    for(int i=0; i<361; i++){
        cumul += hist_grad({0, i});
        hist_grad(0, i) = cumul;
    }

    // Compute the tail histogram of regularity
    Image<double> hist_reg(1, 100);
    float r;
    for(int i=0; i<tree.iNbShapes; i++){
        for(int j=0; j<tree.shapes[i].contour.size(); j++){
            r = rs(tree.shapes[i].contour, s, tree.shapes[i].contour[j], j);
            if(r>0){
                hist_reg(0, std::min(99, (int)(r*100)))++;
            }
        }
    }
    cumul = 0;
    for(int i=0; i<100; i++){
        cumul += hist_reg({0, i});
        hist_reg({0, i}) = cumul;
    }

    std::vector<LsShape> meaningful_shapes;

    for(int i=0; i<tree.iNbShapes; i++){
        double my_nfak = nfakcr(tree.shapes[i].contour, tree.iNbShapes, u, Kc, Ks, s, hist_grad, hist_reg);
        if(my_nfak<epsilon and my_nfak>0){ //meaningful curve
            LsShape shape = tree.shapes[i];
            meaningful_shapes.push_back(tree.shapes[i]);

            if(display){
                Color col = (shape.type==LsShape::INF) ? BLACK : BLACK;
                std::vector<LsPoint>::iterator it, end=shape.contour.end();
                for(it=shape.contour.begin(); it!=end; ++it)
                    drawPoint(it->x, it->y, col);
                noRefreshEnd();
            }
        }
    }
    std::cout<<meaningful_shapes.size()<<std::endl;
}

int main(int argc, char* argv[]) {
    if(argc!=2) {
        std::cerr << "Usage: " << argv[0] << " imageFile" << std::endl;
        return 1;
    }
    Image<byte> im;
    if(! load(im, argv[1])) {
        std::cerr << "Error loading image " << argv[1] << std::endl;
        return 1;
    }
    openWindow(im.width()+1, im.height()+1);
    //display(im);

    int Kc = 100;
    int Ks = 20;
    float s = 8;
    float epsilon = 1e-3;

    TMA_MCRB(im, epsilon, Kc, Ks, s, true);

    endGraphics();
    return 0;
}


