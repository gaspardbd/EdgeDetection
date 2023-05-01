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

void TMA_MCB(Image<byte> im, float epsilon, int K, bool display){
    LsTree tree(im.data(), im.width(), im.height());
    std::cout << "TMA-MCB en cours" << std::endl;
    std::cout << "Shapes: " << tree.iNbShapes << std::endl;

    std::vector<float> v;
    init_H(im, v);
    float min_grad_im = v[0];
    float card_min_grad = card(v, min_grad_im);

    std::vector<LsShape> meaningful_shapes;

    for(int i=0; i<tree.iNbShapes; i++){
        float my_nfak = nfak(tree.shapes[i].contour, tree.iNbShapes, im, v, K, card_min_grad);
        if(my_nfak<epsilon){ //meaningful curve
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

float emilien(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, float K, Image<double>& hist){
    int   n   = contour.size(); //taille tableau=longueur chemin
    int   l   = n;

    std::vector<float> mu;

    FVector<float, 2> grad;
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

    float min_b = +INFINITY;
    float temp_b;
    for(int k=0; k<K and k<n; k++){
        temp_b = b_tilde(l/2, k*l/(2*n), new_H_c(mu[k], hist));
        if(temp_b < min_b){
            min_b = temp_b;
        }
    }
    return Nll*K*min_b;
}

void TMA(Image<byte> u, float epsilon, int K, bool display){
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
        float my_nfak = emilien(tree.shapes[i].contour, tree.iNbShapes, u, K, hist);
        if(my_nfak<epsilon){ //meaningful curve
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

    int K=100;

    TMA(im, 1e-30, K, true);





    //test for tma because not working
    /*Image<float> u_gradient_magnitude = im_gradient_magnitude(im);
    // Compute the tail histogram of the gradient magnitude
    Image<double> hist(1, 361);
    hist.fill(0);
    for (int x = 0; x < im.width(); x++) {
        for (int y = 0; y < im.height(); y++) {
            int bin = (int)u_gradient_magnitude({x, y});
            hist(0, bin)++;
        }
    }
    float cumul = 0;
    for(int i=0; i<361; i++){
        cumul += hist({0, i});
        hist(0, i) = cumul;
    }
    double Nll = tree.iNbShapes;
    for(int i=0; i<tree.iNbShapes; i++){
        double l = tree.shapes[i].contour.size();
        double min_gradient_magnitude = 360;

        for (int j = 0; j < l; j++) {
            int x = tree.shapes[i].contour[j].x;
            int y = tree.shapes[i].contour[j].y;
            if(x>=im.width() or y>=im.height()){
                continue;
            }
            double gradient_magnitude_at_point = gradient_magnitude(im, {x, y});
            min_gradient_magnitude = std::min(min_gradient_magnitude, gradient_magnitude_at_point);
        }
        double nfaC = (double)Nll * pow(new_H_c((int) min_gradient_magnitude, hist), l/2.0);

        if(nfaC<1e-10 and nfaC>0){
            std::cout<<i<<std::endl;
            std::cout<<nfaC<<std::endl;
            break;
        }
    }*/

    /*int i_choice = 6418;
    std::cout<<tree.shapes[i_choice].contour.size()<<std::endl;

    int Nll = tree.iNbShapes;  // Compute the number of leaves in the FLST tree
    Image<float> u_gradient_magnitude;
    u_gradient_magnitude = im_gradient_magnitude(im);

    // Compute the tail histogram of the gradient magnitude
    Image<double> hist(1, 361);
    hist.fill(0);
    for (int x = 0; x < im.width(); x++) {
        for (int y = 0; y < im.height(); y++) {
            int bin = (int)u_gradient_magnitude({x, y});
            hist(0, bin)++;
        }
    }
    double cumul = 0;
    for (int i = 0; i < 361; i++) {
        cumul += hist({0, i});
        hist(0, i) = cumul;
    }
    double l = tree.shapes[i_choice].contour.size();

    std::vector<float> muK;
    std::vector<float> mu_all;
    for(int j=0; j<l; j++){
        int x = tree.shapes[i_choice].contour[j].x;
        int y = tree.shapes[i_choice].contour[j].y;
        if(x>=im.width() or y>=im.height()){
            continue;
        }
        double gradient_magnitude_at_point = gradient_magnitude(im, {x, y});
        if(gradient_magnitude_at_point>0){
            mu_all.push_back(gradient_magnitude_at_point);
        }
    }

    std::sort(mu_all.begin(), mu_all.end());
    for(int j=0; j<100; j++){
        muK.push_back(mu_all[j]);
    }

    std::cout<<TMA_NFA(l, 100, hist, Nll, muK)<<std::endl;*/

    endGraphics();
    return 0;
}


