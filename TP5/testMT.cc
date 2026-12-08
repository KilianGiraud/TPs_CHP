#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <limits.h>
#include <unistd.h>

#include "CLHEP/Random/MTwistEngine.h"

using namespace std;

int main ()
{
   double rn;

   CLHEP::MTwistEngine * myMT = new CLHEP::MTwistEngine();

   myMT->saveStatus("s0.mts");

   for(int i = 1; i < 10; i++)
   {
     rn = myMT>flat();
     // printf("%f\n", rn); or cout << rn << endl;
   }
   myMT->restoreStatus("s0.mts");

   return 0;
}

