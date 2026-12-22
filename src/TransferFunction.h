#ifndef TF
#define TF

#include "util.h"
#include <functional>

class TransferFunction {
    public:
        TransferFunction(){}
        TransferFunction(std::function<REAL(REAL, REAL)> f):G(f){}
        REAL operator()(REAL k, REAL d) {return G(k,d);}
    private:
        std::function<REAL(REAL, REAL)> G;
};
#endif // TF
