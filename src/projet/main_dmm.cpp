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

std::vector< std::vector<LsPoint> > DMM(Image<byte> u, double epsilon, LsTree tree) {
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
        double min_gradient_magnitude = 360;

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

        if (nfaC < epsilon) {
            Sres.push_back(tree.shapes[i].contour);

        }
    }

    return Sres;
}

float TMA_NFA(double l, int K, Image<double>& hist, int Nll, std::vector<float> muK){
    double min_beta = +INFINITY;
    double temp_beta;
    for(int k=0; k<K; k++){
        std::cout<<"l/2: "<<l/2<<" ; k/2: "<<k/2<<" ;hc :"<<new_H_c(muK[k], hist)<<std::endl;
        temp_beta = b_tilde(l/2, k/2, new_H_c(muK[k], hist));
        std::cout<<temp_beta<<std::endl;
        min_beta = std::min(min_beta, temp_beta);
    }
    return Nll*min_beta;
}

bool is_contained(const LsShape& container, const LsShape& contained) {
    if (container.child == nullptr) {
        // container is a leaf node, so it cannot contain any other shape
        return false;
    } else if (container.child == &contained) {
        // contained is the direct child of container
        return true;
    } else {
        // recursively check if any of the children of container contain contained
        LsShape* child = container.child;
        while (child != nullptr) {
            if (is_contained(*child, contained)) {
                return true;
            }
            child = child->child;
        }
        return false;
    }
}



std::vector< std::vector<LsPoint> > TMA(Image<byte> u, double epsilon, LsTree tree, int K) {
    std::vector< LsShape > Sres;
    std::vector< std::vector<LsPoint> > Smax;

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
    double cumul = 0;
    for (int i = 0; i < 361; i++) {
        cumul += hist({0, i});
        hist(0, i) = cumul;
    }

    // Iterate over all closed curves in the FLST tree
    for (int i = 0; i < Nll; i++) {
        // Compute the length of the curve
        double l = tree.shapes[i].contour.size();

        if(l<K){
            continue;
        }

        std::vector<float> muK;
        std::vector<float> mu_all;
        for(int j=0; j<l; j++){
            int x = tree.shapes[i].contour[j].x;
            int y = tree.shapes[i].contour[j].y;
            if(x>=u.width() or y>=u.height()){
                continue;
            }
            double gradient_magnitude_at_point = gradient_magnitude(u, {x, y});
            if(gradient_magnitude_at_point>0){
                mu_all.push_back(gradient_magnitude_at_point);
            }
        }

        if(mu_all.size()<K){
            continue;
        }
        std::sort(mu_all.begin(), mu_all.end());
        for(int j=0; j<K; j++){
            muK.push_back(mu_all[j]);
        }

        float nfaK = TMA_NFA(l, K, hist, Nll, muK);
        std::cout<<nfaK<<std::endl;

        if (nfaK < epsilon) {
            // Add the curve to the set of meaningful boundaries
            Sres.push_back(tree.shapes[i]);

            // Check if the curve is a maximal boundary
            bool is_maximal = true;
            for (int j = 0; j < Sres.size(); j++) {

                if (is_contained(Sres[j], tree.shapes[i])) {
                    is_maximal = false;
                    break;
                }
            }

            if (is_maximal) {
                // Add the curve to the set of maximal boundaries
                Smax.push_back(tree.shapes[i].contour);
            }
        }
    }

    return Smax;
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
    //openWindow(im.width()+1, im.height()+1);
    //std::cout<<im.width()<<" "<<im.height()<<std::endl;

    LsTree tree(im.data(), im.width(), im.height());
    /*std::cout<<"go"<<std::endl;
    std::vector< std::vector<LsPoint> > res = TMA(im, 1e-4, tree, 10);
    std::cout<<"terminé"<<std::endl;
    std::cout<<"meaningful shapes: "<<res.size()<<std::endl;
    std::cout<<"i print"<<std::endl;
    display_shapes(res);
    std::cout<<"i finish"<<std::endl;*/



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

    int i_choice = 6418;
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

    std::cout<<TMA_NFA(l, 100, hist, Nll, muK)<<std::endl;


    endGraphics();
    return 0;
}


