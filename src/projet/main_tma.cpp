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
    float min_grad_im = min_grad(im); //=0 ?
    float card_min_grad = card(v, min_grad_im);

    std::vector<LsShape> meaningful_shapes;

    for(int i=0; i<tree.iNbShapes; i++){
        float my_nfak = nfak(tree.shapes[i].contour, tree.iNbShapes, im, v, K, card_min_grad);
        std::cout<<i<<" "<<my_nfak<<std::endl;
        if(my_nfak<epsilon){ //meaningful curve
            LsShape s = tree.shapes[i];
            meaningful_shapes.push_back(tree.shapes[i]);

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


void fast_TMA_MCB(Image<byte> im, float epsilon, int K, bool display){
    LsTree tree(im.data(), im.width(), im.height());
    std::cout << "TMA-MCB en cours" << std::endl;
    std::cout << "Shapes: " << tree.iNbShapes << std::endl;

    std::vector<float> v;
    init_H(im, v);
    float min_grad_im = min_grad(im); //=0 ?
    float card_min_grad = card(v, min_grad_im);


    std::cout<<"debut du tri - grand_mu"<<std::endl;
    std::vector< std::vector<float> > grand_mu;
    FVector<float, 2> grad;
    std::vector<LsPoint> contour;
    int l, x, y;
    for(int i=0; i<tree.iNbShapes; i++){
        std::vector<float> mu;

        contour = tree.shapes[i].contour;
        l       = contour.size();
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
        grand_mu.push_back(mu);
    }
    std::cout<<"fin du tri - grand_mu"<<std::endl;

    std::vector<LsShape> meaningful_shapes;

    for(int i=0; i<tree.iNbShapes; i++){
        float my_nfak = fast_nfak(tree.shapes[i].contour, tree.iNbShapes, v, grand_mu[i], K, card_min_grad);
        std::cout<<i<<" "<<my_nfak<<std::endl;
        if(my_nfak<epsilon){ //meaningful curve
            LsShape s = tree.shapes[i];
            meaningful_shapes.push_back(tree.shapes[i]);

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
    std::vector<float> v;
    init_H(im, v);

    TMA_MCB(im, 10e-2, K, true);

    endGraphics();
    return 0;
}


