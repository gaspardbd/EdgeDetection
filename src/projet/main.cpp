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
using namespace Imagine;


//modifié depuis emilien
//seconde modification depuis emilien

float H(Image<byte> im, float mu){ //slow H
    size_t numerateur   = 0;
    size_t denominateur = 0;

    for(int i=0; i<im.width(); i++){
        for(int j=0; j<im.height(); j++){
            FVector<float, 2> grad;
            grad = gradient(im, {i, j});
            float Dux_norm = sqrt(pow(grad.x(), 2)+pow(grad.y(), 2));

            if(Dux_norm > mu){
                numerateur++;
            }
            denominateur++;
        }

    }

    //std::cout<<numerateur<<" "<<denominateur<<std::endl;

    return float(numerateur)/float(denominateur);
}

void init_H(Image<byte> im, std::vector<float>& v){
    FVector<float, 2> grad;
    float norm;
    for(int i=0; i<im.width(); i++){
        for(int j=0; j<im.height(); j++){
            grad = gradient(im, {i, j});
            norm = sqrt(pow(grad.x(), 2)+pow(grad.y(), 2));
            v.push_back(norm);
        }
    }
    std::sort(v.begin(), v.end());
}
float lower_bound(const std::vector<float>& v, float value) {
    int i = 0;
    int size = v.size();
    while (i < size && v[i] <= value) {
        ++i;
    }
    return i;
}
float new_lower_bound(const std::vector<float>& v, float value) {
    int left = 0;
    int right = v.size() - 1;

    while (left <= right) {
        int mid = left + (right - left) / 2;

        if (v[mid] <= value) {
            left = mid + 1;
        } else {
            right = mid - 1;
        }
    }

    return left;
}


float card(const std::vector<float> &v, float value){
    return v.size()-new_lower_bound(v, value);
}
float H(std::vector<float> v, float mu, float card_min_grad){ //fast H
    float a = card(v, mu);
    return card(v, mu)/card_min_grad;
}

float min_grad(Image<byte> im){//vaut 0 à priori
    float min_du = +INFINITY;
    for(int i=0; i<im.width(); i++){
        for(int j=0; j<im.height(); j++){
            FVector<float, 2> grad;
            grad = gradient(im, {i, j});

            float Dux_norm = sqrt(pow(grad.x(), 2)+pow(grad.y(), 2));

            if(Dux_norm < min_du){
                min_du = Dux_norm;
            }
        }
    }
    return min_du;
}

float min_grad(Image<byte> im, std::vector<LsPoint> courbe){ //trouve le minimum du gradient de l'image sur une courbe
    float min_du = +INFINITY;

    for(int i=0; i<courbe.size(); i++){
        FVector<float, 2> grad;
        if(courbe[i].x < im.width() and courbe[i].y < im.height()){
            grad = gradient(im, {courbe[i].x, courbe[i].y});
        }else{
            grad = {+0, +0};
        }

        float Dux_norm = sqrt(pow(grad.x(), 2)+pow(grad.y(), 2));

        if(Dux_norm < min_du){
            min_du = Dux_norm;
        }
    }

    return min_du;
}



/*float lenght(const std::vector<LsPoint>& contour){//NE SERT A RIEN car on avance jamais en diagonale
    float l=0.0;
    int n = contour.size();
    for(int i=1; i<=n; i++){ // <= car c'est une courbe FERMEE, donc on compte aussi la fin, d'ou le modulo
        l+= norme2(contour[i%n]-contour[i-1]);
    }
    return l;
}*/


float nfac(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& v, float card_min_grad){
    int   l   = contour.size();
    float min = min_grad(im, contour);
    float Hc  = H(v, min, card_min_grad);

    return Nll * pow(Hc, l/2);
}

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
//VIannaaaaaaaayyy

#include <math.h>
#define MAXIT 100
#define EPS 3.0e-7
#define FPMIN 1.0e-30

LsPoint operator-(LsPoint a, LsPoint b){ //marche pas ....?? invalid operands to binary expression
    LsPoint c;
    c.x = a.x - b.x;
    c.y = a.y - b.y;
    return c;
}

float norme2(LsPoint a){
    float norme = sqrt(a.x*a.x+a.y*a.y);
    return norme;
}

double gammln(double xx)
{
    double x,y,tmp,ser;
    static double cof[6]={76.18009172947146,-86.50532032941677,
                    24.01409824083091,-1.231739572450155,
                    0.1208650973866179e-2,-0.5395239384953e-5};
    int j;

    y=x=xx;
    tmp=x+5.5;
    tmp -= (x+0.5)*log(tmp);
    ser=1.000000000190015;
    for (j=0;j<=5;j++) ser += cof[j]/++y;
    return -tmp+log(2.5066282746310005*ser/x);
}


float betacf(float a, float b, float x){
    int m,m2;
    float aa,c,d,del,h,qab,qam,qap;
    qab=a+b;
    qap=a+1.0;
    qam=a-1.0;
    c=1.0;
    d=1.0-qab*x/qap;
    if (fabs(d) < FPMIN) d=FPMIN;
    d=1.0/d;
    h=d;
    for(m=1; m<=MAXIT; m++){
        m2=2*m;
        aa=m*(b-m)*x/((qam+m2)*(a+m2));
        d=1.0+aa*d;
        if (fabs(d) < FPMIN) d=FPMIN;
        c=1.0+aa/c;
        if (fabs(c) < FPMIN) c=FPMIN;
        d=1.0/d;
        h *= d*c;
        aa = -(a+m)*(qab+m)*x/((a+m2)*(qap+m2));
        d=1.0+aa*d;
        if (fabs(d) < FPMIN) d=FPMIN;
        c=1.0+aa/c;
        if (fabs(c) < FPMIN) c=FPMIN;
        d=1.0/d;
        del=d*c;
        h *= del;
        if (fabs(del-1.0) < EPS) break;
    }
    if (m>MAXIT){
        std::cout<<"a or b too big, or MAXIT too small in betacf"<<std::endl;
    }
    return h;
}

float betai(float x, float a, float b){
    float bt;
    if(x<0.0 || x>1.0){
        std::cout<<"x "<<x<<std::endl;
        std::cout<<"bad x in routine betai"<<std::endl;
    } else if(x==0.0 || x==1.0){
        bt = 0.0;
    } else{
        bt=exp(gammln(a+b)-gammln(a)-gammln(b)+a*log(x)+b*log(1.0-x));
    }

    if(x<(a+1.0)/(a+b+2.0)){
        return bt*betacf(a,b,x)/a;
    }else{
        return 1.0-bt*betacf(b,a,1.0-x)/b;
    }
}

float b_tilde(float n, float k, float p){
    float res = betai(p, k, n-k+1);
    return res;
}

float nfak(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& v, float K, float card_min_grad){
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
        temp_b = b_tilde(l/2, k*l/(2*n), H(v, mu[k], card_min_grad));
        if(temp_b < min_b){
            min_b = temp_b;
        }
    }
    return Nll*K*min_b;
}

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
    /*LsTree tree(im.data(), im.width(), im.height());
    std::cout << "Shapes: " << tree.iNbShapes << std::endl;
    int K=100;*/
    std::vector<float> v;
    init_H(im, v);

    DMM_MCB(im, 10e-5, true);


    endGraphics();
    return 0;
}


