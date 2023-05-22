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

    //display(im);
#if 1
    double epsilon = 1e-03;
    std::cout<<"go for DMM-MCB"<<std::endl;
    std::cout<<"epsilon: "<<epsilon<<std::endl;
    std::vector< std::vector<LsPoint> > res = DMM_MCB(im, epsilon);
    std::cout<<"terminé"<<std::endl;
    std::cout<<"meaningful shapes: "<<res.size()<<std::endl;
    display_shapes(res);
#else
    /*LsTree tree(im.data(), im.width(), im.height());
    int r;
    std::vector< std::vector<LsPoint> > Sres;
    for(int i=0; i<tree.iNbShapes; i++){
        r = rand()%6;
        if(r==5){
            Sres.push_back(tree.shapes[i].contour);
        }
    }
    display_shapes(Sres);*/
#endif


    endGraphics();
    return 0;
}


