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

void DMM_MCB(Image<byte> im, float epsilon, bool display){
    LsTree tree(im.data(), im.width(), im.height());
    std::cout << "DMM-MCB en cours" << std::endl;
    std::cout << "Shapes: " << tree.iNbShapes << std::endl;

    std::vector<float> v;
    init_H(im, v);
    float min_grad_im = min_grad(im); //=0 ?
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
                Color col = (s.type==LsShape::INF) ? BLUE: BLUE; //? BLUE: RED;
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
    display(im);
    std::vector<float> v;
    init_H(im, v);
    std::cout<<"initH terminé"<<std::endl;
    //DMM_MCB(im, 10e-1, true);




    /*std::vector<float> w;
    std::cout<<"initS debut"<<std::endl;
    init_Hs(im, w, 5);
    std::cout<<"initS finit"<<std::endl;

    float min_grad_im   = v[0]; //=0 ?
    float card_min_grad = card(v, min_grad_im);

    float min_grad_rs   = w[0]; //=0 ?
    float card_min_rs   = card(w, min_grad_rs);

    LsTree tree(im.data(), im.width(), im.height());
    std::cout<<"nb shapes: "<<tree.iNbShapes<<std::endl;
    float temp_nfa;
    for(int i=0; i<tree.iNbShapes; i++){
       temp_nfa = NFA_R(tree.shapes[i].contour, tree.iNbShapes, im, w, 5, card_min_rs);
       if(temp_nfa<1){
           std::cout<<i<<" "<<temp_nfa<<std::endl;
       }
    }*/

    int to_plot[] = {0,
            1,
            3,
            4,
            5,
            6,
            7,
            8,
            9,
            10,
            11,
            12,
            13,
            14,
            15,
            16,
            17,
            18,
            20,
            21,
            6356,
            6359,
            6360,
            6361,
            6365,
            6368,
            6371,
            6372,
            6374,
            6375,
            6377,
            6378,
            6379,
            6381,
            6382,
            6383,
            6384,
            6385,
            6386,
            6387,
            6390,
            6391,
            6392,
            6407,
            6408,
            6409,
            6410,
            6411,
            6412,
            6413,
            6414,
            6415,
            6416,
            6417,
            6418,
            6419,
            6420,
            6423,
            14259,
            14265,
            14290,
            14291,
            15002,
            15004,
            15006,
            15007,
            15073,
            15074,
            15075,
            15078,
            15079,
            15081,
            15086,
            15157,
            15161,
            15167,
            15184,
            17045};

    LsTree tree(im.data(), im.width(), im.height());
    for(int i=0; i<78; i++){
        LsShape s = tree.shapes[i];
        Color col = (s.type==LsShape::INF) ? BLUE: BLUE; //? BLUE: RED;
        std::vector<LsPoint>::iterator it, end=s.contour.end();
        for(it=s.contour.begin(); it!=end; ++it)
            drawPoint(it->x, it->y, col);
        noRefreshEnd();
    }


    endGraphics();
    return 0;
}


