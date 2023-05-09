#include <Imagine/Images.h>
#include "../tree.h"
#include <iostream>
using namespace Imagine;
#include "tools.h"
#include "tools_dmm.h"
#include <math.h>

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

float H_c(float mu, Image<double>& hist){
    return ( hist({0, 360}) - hist({0, (int)mu}) )/ ( hist({0, 360}) - hist({0, 0}) );
}

std::vector< std::vector<LsPoint> > DMM_MCB(Image<byte>& u, double epsilon) {
    LsTree tree(u.data(), u.width(), u.height());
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
        double nfaC = (double)Nll * pow(H_c((int) min_gradient_magnitude, hist), l/2.0);
        // If the normalized false alarm rate is less than the threshold epsilon, then add the curve to the set of meaningful boundaries

        if (nfaC < epsilon) {
            Sres.push_back(tree.shapes[i].contour);

        }
    }

    return Sres;
}

float H_s(float r, Image<double>& hist){
    return ( hist({0, 99}) - hist({0, std::min(99, (int)(r*100))}) )/ ( hist({0, 99}) - hist({0, 0}) );
}

std::vector< std::vector<LsPoint> > DMM_MRB(Image<byte>& u, double epsilon, float s) {
    LsTree tree(u.data(), u.width(), u.height());
    std::vector< std::vector<LsPoint> > Sres;  // Initialize the set of meaningful boundaries to be empty
    int Nll = tree.iNbShapes;  // Compute the number of leaves in the FLST tree
    Image<float> u_gradient_magnitude;
    u_gradient_magnitude = im_gradient_magnitude(u);

    // Compute the tail histogram of the gradient magnitude
    Image<double> hist(1, 100);
    float r;
    for(int i=0; i<tree.iNbShapes; i++){
        for(int j=0; j<tree.shapes[i].contour.size(); j++){
            r = rs(tree.shapes[i].contour, s, tree.shapes[i].contour[j], j);
            if(r>0){
                hist(0, std::min(99, (int)(r*100)))++;
            }
        }
    }
    double cumul = 0;
    for(int i=0; i<100; i++){
        cumul += hist({0, i});
        hist({0, i}) = cumul;
    }

    // Iterate over all closed curves in the FLST tree
    for (int i = 0; i < Nll; i++) {

        // Compute the length of the curve
        double l = tree.shapes[i].contour.size();
        // Compute the minimum gradient magnitude over all points in the curve
        double min_r = 2;

        for (int j = 0; j < l; j++) {
            int x = tree.shapes[i].contour[j].x;
            int y = tree.shapes[i].contour[j].y;
            if(x>=u.width() or y>=u.height()){
                continue;
            }
            double r_at_point = rs(tree.shapes[i].contour, s, tree.shapes[i].contour[j], j);
            min_r = std::min(min_r, r_at_point); //rho
        }


        // Compute the normalized false alarm rate for the curve
        double nfaC = (double)Nll * pow(H_s(min_r, hist), l/(2.0));
        // If the normalized false alarm rate is less than the threshold epsilon, then add the curve to the set of meaningful boundaries

        if (nfaC < epsilon and nfaC > 0) {
            Sres.push_back(tree.shapes[i].contour);

        }
    }

    return Sres;
}

std::vector< std::vector<LsPoint> > DMM_MCRB(Image<byte>& u, double epsilon, float s) {
    LsTree tree(u.data(), u.width(), u.height());
    std::vector< std::vector<LsPoint> > Sres;  // Initialize the set of meaningful boundaries to be empty
    int Nll = tree.iNbShapes;  // Compute the number of leaves in the FLST tree
    Image<float> u_gradient_magnitude;
    u_gradient_magnitude = im_gradient_magnitude(u);

    // Compute the tail histogram of regularity
    Image<double> hist_r(1, 100);
    hist_r.fill(0);
    float r;
    for(int i=0; i<tree.iNbShapes; i++){
        for(int j=0; j<tree.shapes[i].contour.size(); j++){
            r = rs(tree.shapes[i].contour, s, tree.shapes[i].contour[j], j);
            if(r>0){
                hist_r(0, std::min(99, (int)(r*100)))++;
            }
        }
    }
    double cumul = 0;
    for(int i=0; i<100; i++){
        cumul += hist_r({0, i});
        hist_r({0, i}) = cumul;
    }

    // Compute the tail histogram of the gradient magnitude
    Image<double> hist_g(1, 361);
    hist_g.fill(0);
    for (int x = 0; x < u.width(); x++) {
        for (int y = 0; y < u.height(); y++) {
            int bin = (int)u_gradient_magnitude({x, y});
            hist_g(0, bin)++;
        }
    }
    cumul = 0;
    for(int i=0; i<361; i++){
        cumul += hist_g({0, i});
        hist_g(0, i) = cumul;
    }

    // Iterate over all closed curves in the FLST tree
    for (int i = 0; i < Nll; i++) {

        // Compute the length of the curve
        double l = tree.shapes[i].contour.size();
        // Compute the minimum regularity  over all points in the curve
        double min_r = 2;
        double min_gradient_magnitude = 360;

        for (int j = 0; j < l; j++) {
            int x = tree.shapes[i].contour[j].x;
            int y = tree.shapes[i].contour[j].y;
            if(x>=u.width() or y>=u.height()){
                continue;
            }
            double r_at_point = rs(tree.shapes[i].contour, s, tree.shapes[i].contour[j], j);
            min_r = std::min(min_r, r_at_point); //rho

            double gradient_magnitude_at_point = gradient_magnitude(u, {x, y});
            min_gradient_magnitude = std::min(min_gradient_magnitude, gradient_magnitude_at_point);
        }

        // Compute the normalized false alarm rate for the curve
        double nfaC = (double)Nll * pow(H_s(min_r, hist_r), l/(2.0)) * pow(H_c((int) min_gradient_magnitude, hist_g), l/2.0);;
        // If the normalized false alarm rate is less than the threshold epsilon, then add the curve to the set of meaningful boundaries

        if (nfaC < epsilon and nfaC > 0) {
            Sres.push_back(tree.shapes[i].contour);
        }
    }

    return Sres;
}


