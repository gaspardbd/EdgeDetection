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
#include "tools_dmm.h"
using namespace Imagine;


void DMM_MCB(Image<byte> im, float epsilon, bool display){ //Ultra Slow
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


    /*std::cout<<"go"<<std::endl;
    std::vector< std::vector<LsPoint> > res = DMM(im, 1e-4);
    std::cout<<"terminé"<<std::endl;
    std::cout<<"meaningful shapes: "<<res.size()<<std::endl;
    display_shapes(res);*/

    /*LsTree tree(im.data(), im.width(), im.height());
    int i=0;
    for(int k=3000; k<tree.iNbShapes; k++){
        if(tree.shapes[k].contour.size()>150 and tree.shapes[k].contour.size()<2540){
            i=k;
            break;
        }
    }
    std::cout<<tree.shapes[i].contour.size()<<std::endl;
    for(int j=0; j<tree.shapes[i].contour.size(); j++){
        float r = rs(tree.shapes[i].contour, 10, tree.shapes[i].contour[j], j);
        std::cout<<r<<std::endl;
    }
    std::vector< std::vector<LsPoint> > one_shape;
    one_shape.push_back(tree.shapes[i].contour);
    display_shapes(one_shape);*/

    std::cout<<"go"<<std::endl;
    //std::vector< std::vector<LsPoint> > res1 = DMM(im, 1e-30);
    std::vector< std::vector<LsPoint> > res2 = DMM_MCRB(im, 1e-100, 20);
    std::cout<<"terminé"<<std::endl;
    std::cout<<"meaningful shapes: "<<res2.size()<<std::endl;
    display_shapes(res2);




    endGraphics();
    return 0;
}


