#include <stdio.h>
#include <iostream>



using namespace std;



struct Parametros
{
    double pi_v = 9.0e-1; //taxa de replicacao viral
    double k_a = 2.0e-3; //depuracao viral anticorpos
    double alfa_n = 2.0e-2; //homeostase das B naive
    double beta_n = 8.6e-4;    //ativacao das B naive pelo virus
    double beta_am = 2.3e-4;    //diferenca de B ativada em B memoria
    double gamma_ma = 8.2e-3;    //reativacao de B memoria e b ativada virus
    double delta_a = 3.7e-1;    //decaimento natural da B ativada virus
    double ro_m = 1.0;       //proliferacao das B memoria
    double r_m = 3.2;       //producao de anticorpos por B ativada
    double r_a = 3.6e-1;   //producao de anticorpos por B memoria
    double delta_A = 4.0e-2;   //decaimento natural dos antcorpos
    double BMmax = 5.0e1;  //capacidade maxima de B memoria
    double BN0 = 350.0; //valor basal de B naive
    };

struct Estado
{
    double V; //virus
    double BN;//linfocito B naive
    double BA;//linfocito B
    double BM; //linfocitos B de memoria
    double A; //anticorpos
};
    

Estado derivadas(const Estado &y, const Parametros &p) {
Estado e;
    e.V  = p.pi_v * y.V - p.k_a * y.V * y.A; //equacao 4
    e.BN = p.alfa_n * (p.BN0 - y.BN) - p.beta_n * y.V * y.BN; //equacao 5
    e.BA = p.beta_n * y.V * y.BN - p.beta_am * y.BA + p.gamma_ma * y.BM * y.V - p.delta_a * y.BA; //equacao 6
    e.BM = p.beta_am * y.BA + p.ro_m * y.BM * (1.0 - y.BM / p.BMmax) - p.gamma_ma * y.BM * y.V; //equacao 7
    e.A  = p.r_m * y.BA + p.r_a * y.BM - p.delta_A * y.A; //equacao 8
    return e;
}


/*
    O objetivo dessa funcao é calcular a soma de a+x.b, em cada campo, ddevolvendo um novo Estado. 
    São usados nos passos intermediários do RK4
    a -> é o estado de partida
    b -> é o estado que será somado e multiplicado por s
    x ->um escalar
*/

Estado somar(Estado &a, Estado &b, double x) {
    Estado r;
    r.V  = a.V  + x * b.V;
    r.BN = a.BN + x * b.BN;
    r.BA = a.BA + x * b.BA;
    r.BM = a.BM + x * b.BM;
    r.A  = a.A  + x * b.A;
    return r;
}


//RUNGE-KUTTA DE 4ª ordem


Estado rk4(Estado &y, double h, const Parametros &p) {
    Estado k1 = derivadas(y, p);
    Estado k2 = derivadas(somar(y, k1, h / 2.0), p);
    Estado k3 = derivadas(somar(y, k2, h / 2.0), p);
    Estado k4 = derivadas(somar(y, k3, h), p);
 
    Estado r;
    r.V  = y.V  + h / 6.0 * (k1.V  + 2.0 * k2.V  + 2.0 * k3.V  + k4.V);
    r.BN = y.BN + h / 6.0 * (k1.BN + 2.0 * k2.BN + 2.0 * k3.BN + k4.BN);
    r.BA = y.BA + h / 6.0 * (k1.BA + 2.0 * k2.BA + 2.0 * k3.BA + k4.BA);
    r.BM = y.BM + h / 6.0 * (k1.BM + 2.0 * k2.BM + 2.0 * k3.BM + k4.BM);
    r.A  = y.A  + h / 6.0 * (k1.A  + 2.0 * k2.A  + 2.0 * k3.A  + k4.A);
    return r;
}


int main (){

    Parametros p;
    Estado y = {10.0, 350.0, 0.0, 0.0, 0.0};  

    double h = 0.001; //passo de tempo em dias
    int passos = 120000; //120 dias / 0.001

    cout<< "t V BN BA BM A" << endl;

    for (int i = 0; i <= passos; i++) {
        if (i % 1000 == 0) { //imprime a cada 1 dia
            cout << i * h << " " << y.V << " " << y.BN << " " << y.BA << " "
                 << y.BM << " " << y.A << endl;
        }
        y = rk4(y, h, p);
    }


    return 0;
}



   
