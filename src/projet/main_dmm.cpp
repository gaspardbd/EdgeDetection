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

/*void DMM_MCB(Image<byte> im, float epsilon, bool display){
    LsTree tree(im.data(), im.width(), im.height());
    std::cout << "DMM-MCB en cours" << std::endl;
    std::cout << "Shapes: " << tree.iNbShapes << std::endl;

    std::vector<float> v;
    init_H(im, v);
    float min_grad_im = v[0]; //=0 ?
    float card_min_grad = card(v, min_grad_im);


    std::vector<LsShape> meaningful_shapes;
    float current_nfa;

    std::cout<<"meaningful shapes"<<std::endl;
    for(int i=0; i<tree.iNbShapes; i++){
        current_nfa = nfac(tree.shapes[i].contour, tree.iNbShapes, im, v, card_min_grad);
        if(current_nfa<epsilon){ //meaningful curve
            LsShape s = tree.shapes[i];
            meaningful_shapes.push_back(tree.shapes[i]);
            std::cout<<i<<" "<<current_nfa<<std::endl;

            if(display){
                Color col = (s.type==LsShape::INF) ? BLACK: BLACK; //? BLUE: RED;
                std::vector<LsPoint>::iterator it, end=s.contour.end();
                for(it=s.contour.begin(); it!=end; ++it)
                    drawPoint(it->x, it->y, col);
                noRefreshEnd();
            }
        }
    }
    std::cout<<meaningful_shapes.size()<<std::endl;
}*/

#include <vector>
#include <algorithm>
#include <cmath>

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

// Compute the ε-meaningful boundaries in image u
std::vector< std::vector<LsPoint> > compute_epsilon_meaningful_boundaries(Image<byte> u, double epsilon, LsTree tree) {
    std::vector< std::vector<LsPoint> > Sres;  // Initialize the set of meaningful boundaries to be empty
    int Nll = tree.iNbShapes;  // Compute the number of leaves in the FLST tree
    Image<float> u_gradient_magnitude;
    u_gradient_magnitude = im_gradient_magnitude(u);



    // Compute the tail histogram of the gradient magnitude
    Image<double> hist(1, 100);
    hist.fill(0);
    for (int x = 0; x < u.width(); x++) {
        for (int y = 0; y < u.height(); y++) {
            int bin = (int)std::min(99.0, std::max(0.0, u_gradient_magnitude(x, y) / 2.55));
            hist(0, bin)++;
        }
    }
    hist = cumsum(hist);

    // Iterate over all closed curves in the FLST tree
    for (int i = 0; i < Nll; i++) {

        // Compute the length of the curve
        double l = tree.shapes[i].contour.size();
        // Compute the minimum gradient magnitude over all points in the curve
        double min_gradient_magnitude = 255;

        for (int j = 0; j < l; j++) {
            int x = tree.shapes[i].contour[j].x;
            int y = tree.shapes[i].contour[j].y;
            if(x>=u.width() or y>=u.height()){
                continue;
            }
            double gradient_magnitude_at_point = gradient_magnitude(u, {x, y});
            min_gradient_magnitude = std::min(min_gradient_magnitude, gradient_magnitude_at_point);
        }


        // Compute the normalized false alarm rate for the curve
        double nfaC = (double)Nll * pow((hist({0, 99})-hist({0, (int)std::min(99.0, min_gradient_magnitude/2.55)}))/hist({0, 99}), l/2.0);
        // If the normalized false alarm rate is less than the threshold epsilon, then add the curve to the set of meaningful boundaries

        if (nfaC < epsilon and nfaC >0) {
            Sres.push_back(tree.shapes[i].contour);

        }
    }

    return Sres;
}

float new_H_c(float mu, Image<double>& hist){
    return ( hist({0, 360}) - hist({0, (int)mu}) )/ ( hist({0, 360}) - hist({0, 0}) );
}

std::vector< std::vector<LsPoint> > new_compute_epsilon_meaningful_boundaries(Image<byte> u, double epsilon, LsTree tree) {
    std::vector< std::vector<LsPoint> > Sres;  // Initialize the set of meaningful boundaries to be empty
    int Nll = tree.iNbShapes;  // Compute the number of leaves in the FLST tree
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

    // Iterate over all closed curves in the FLST tree
    for (int i = 0; i < Nll; i++) {

        // Compute the length of the curve
        double l = tree.shapes[i].contour.size();
        // Compute the minimum gradient magnitude over all points in the curve
        double min_gradient_magnitude = 255;

        for (int j = 0; j < l; j++) {
            int x = tree.shapes[i].contour[j].x;
            int y = tree.shapes[i].contour[j].y;
            if(x>=u.width() or y>=u.height()){
                continue;
            }
            double gradient_magnitude_at_point = gradient_magnitude(u, {x, y});
            min_gradient_magnitude = std::min(min_gradient_magnitude, gradient_magnitude_at_point);
        }


        // Compute the normalized false alarm rate for the curve
        double nfaC = (double)Nll * pow(new_H_c((int) min_gradient_magnitude, hist), l/2.0);
        // If the normalized false alarm rate is less than the threshold epsilon, then add the curve to the set of meaningful boundaries

        if (nfaC < epsilon and nfaC >0) {
            Sres.push_back(tree.shapes[i].contour);

        }
    }

    return Sres;
}


void display_shapes(std::vector< std::vector<LsPoint> >& Sres){
    for(int i=0; i<Sres.size(); i++){
        Color col = BLACK;
        std::vector<LsPoint>::iterator it, end=Sres[i].end();
        for(it=Sres[i].begin(); it!=end; ++it)
            drawPoint(it->x, it->y, col);
        noRefreshEnd();
    }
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
    std::cout<<im.width()<<" "<<im.height()<<std::endl;

    std::cout<<"go"<<std::endl;
    LsTree tree(im.data(), im.width(), im.height());
    std::vector< std::vector<LsPoint> > res = new_compute_epsilon_meaningful_boundaries(im, 1e-50, tree);
    std::cout<<"terminé"<<std::endl;
    std::cout<<"meaningful shapes: "<<res.size()<<std::endl;
    std::cout<<"i print"<<std::endl;
    display_shapes(res);
    std::cout<<"i finish"<<std::endl;



    //display(im);
    /*std::vector<float> v;
    init_H(im, v);
    std::cout<<"initH terminé"<<std::endl;
    DMM_MCB(im, 1e-30, true);*/

    /*
    //first version
    std::vector<float> v;
    init_H(im, v);
    float min_grad_im = v[0]; //=0 ?
    float card_min_grad = card(v, min_grad_im);

    //second version
    Image<float> u_gradient_magnitude;
    u_gradient_magnitude = im_gradient_magnitude(im);
    Image<double> hist(1, 361);
    hist.fill(0);
    for (int x = 0; x < im.width(); x++) {
        for (int y = 0; y < im.height(); y++) {
            int bin = (int)u_gradient_magnitude({x, y});
            hist(0, bin)++;
        }
    }
    float cumul = 0;
    Image<double> new_hist(1, 360);
    for(int i=0; i<361; i++){
        cumul += hist({0, i});
        hist(0, i) = cumul;
    }
    for(int i=1; i<361; i++){
        cumul += hist({0, i});
        new_hist(0, i-1) = cumul;
    }

    //test
    float mu=200;
    std::cout<<H_c(v, mu, card_min_grad)<<std::endl;
    std::cout<<( hist({0, 360}) - hist({0, (int)mu}) )/ ( hist({0, 360}) - hist({0, 0}) )<<std::endl;
    */


    endGraphics();
    return 0;
}


