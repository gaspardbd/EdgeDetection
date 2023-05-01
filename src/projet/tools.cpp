#include <Imagine/Images.h>
#include "../tree.h"
#include <iostream>
using namespace Imagine;
#include "tools.h"
#include <math.h>
#define MAXIT 100
#define EPS 3.0e-7
#define FPMIN 1.0e-30



float H_c(Image<byte> im, float mu){ //slow H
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
float H_c(std::vector<float> v, float mu, float card_min_grad){ //fast H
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
    float Hc  = H_c(v, min, card_min_grad);

    return Nll * pow(Hc, l/2);
}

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

double betacf(float a, float b, float x){
    int m,m2;
    double aa,c,d,del,h,qab,qam,qap;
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

double betai(float x, float a, float b){
    double bt;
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

//b_tilde(l/2, k/2, new_H_c(muK[k], hist));
double b_tilde(float n, float k, float p){
    //std::cout<<"p: "<<p<<"; k: "<<k<<"; n-k+1: "<<n-k+1<<std::endl;
    double res = betai(p, k, n-k+1);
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
        temp_b = b_tilde(l/2, k*l/(2*n), H_c(v, mu[k], card_min_grad));
        if(temp_b < min_b){
            min_b = temp_b;
        }
    }
    return Nll*K*min_b;
}

float fast_nfak(const std::vector<LsPoint>& contour, int Nll, const std::vector<float>& v, const std::vector<float>& mu, float K, float card_min_grad){
    int   n   = contour.size(); //taille tableau=longueur chemin
    int   l   = n;

    float min_b = +INFINITY;
    float temp_b;
    for(int k=0; k<K and k<n; k++){
        temp_b = b_tilde(l/2, k*l/(2*n), H_c(v, mu[k], card_min_grad));
        if(temp_b < min_b){
            min_b = temp_b;
        }
    }
    return Nll*K*min_b;
}

float rs(const std::vector<LsPoint>& contour, float s, LsPoint x, int i){ //on dit ou on est sur la courbe
    //a priori x=contour[i]
    int l = contour.size();
    if(2*s>l){
        //std::cout<<"erreur taille!"<<std::endl;
        return 0;
    }
    return std::max( i-s>=0             ? norme2(contour[i]-contour[i-s]) : -INFINITY,
                     i+s<contour.size() ? norme2(contour[i]-contour[i+s]) : -INFINITY)/s;
}
void init_Hs(Image<byte> im, std::vector<float>& v, LsTree tree, int s){//casse tree ?????
    std::vector<LsPoint> contour;
    LsPoint x;
    for(int k=0; k<tree.iNbShapes; k++){
        contour = tree.shapes[k].contour;
        for(int i=0; i<contour.size(); i++){
            x = contour[i];
            v.push_back(rs(contour, s, x, i));
        }
    }
    std::sort(v.begin(), v.end());
}
void init_Hs(Image<byte> im, std::vector<float>& v, int s){//variante qui casse pas tree ?????
    LsTree tree(im.data(), im.width(), im.height());
    std::vector<LsPoint> contour;
    LsPoint x;
    for(int k=0; k<tree.iNbShapes; k++){
        contour = tree.shapes[k].contour;
        for(int i=0; i<contour.size(); i++){
            x = contour[i];
            v.push_back(rs(contour, s, x, i));
        }
    }
    std::sort(v.begin(), v.end());
}
float H_s(std::vector<float> w, float r, float card_min_rs){ //fast H
    return card(w, r)/card_min_rs;
}

float mu(Image<byte> im, std::vector<LsPoint> courbe){
    return min_grad(im, courbe);
}

float rho(Image<byte> im, std::vector<LsPoint> courbe, float s){
    float min_rs = +INFINITY;
    float temp;

    for(int i=0; i<courbe.size(); i++){
        temp = rs(courbe, s, {courbe[i].x, courbe[i].y}, i);
        if(temp < min_rs){
            min_rs = temp;
        }
    }

    return min_rs;
}

float NFA_R(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& w, float s, float card_min_rs){
    float my_rho = rho(im, contour, s);
    float l      = contour.size();
    return Nll*pow(H_c(w, my_rho, card_min_rs), l/(2*s));
}

float NFA_CR(const std::vector<LsPoint>& contour, int Nll, Image<byte> im, const std::vector<float>& v, const std::vector<float>& w, float s, float card_min_grad, float card_min_rs){ //definition (15)
    float my_rho = rho(im, contour, s);
    float my_mu  = mu(im, contour);
    float l      = contour.size();
    return Nll*std::max(pow(H_c(v, my_mu, card_min_grad), l/2 ),
                        pow(H_s(w, my_rho, card_min_rs) , l/s));
}
