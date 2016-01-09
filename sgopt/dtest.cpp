#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;


  double round(double x, size_t prec)
  {
    
    double base = powf(10.0, prec);
    double num = floor(x * base + 0.5) / base;

    cout << "ARRRRRRRRRRR " << base << endl;

    return num;
  }


int main(){
	
	//double prec = 4;
	//double base = powf(10.0, prec);
	//cout << floor(10.2354 * base + 0.5) / base << endl;

	cout << setprecision(20) << round(10.2354394587, 8) << endl;

	return 0;
}
