/* cells.h: the eps-cells and starting guesses.  Unit u = 2^-16.  Cell k is
 * centred at c with half-width 4 n u in the disc and is used on 3/4 of it.  */
static const int celln[]={28,28,30,30,32,32,32,32,34,34,34,34,16,16,20,20,20,20,48,48,48,48,48,48,48,48,48,48,48,48,48,48,28,28};
/* bit 0: wide setting, bit 1: narrow setting, bit 2: wide count is 1 (else 2),
 * bit 3: wide setting with the kappa window reaching to .84375 */
static const int cellset[]={1,1,1,1,1,1,1,1,1,1,1,1,9,9,2,2,2,2,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5};
static const int cellD2[]={0,0,0,0,0,0,0,0,0,0,0,0,1,1,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0};
/* height of the contour: certified to exceed the energy bound of the cell */
static const int celltop[]={20,20,18,18,17,17,16,16,15,15,14,14,14,14,13,13,13,13,13,13,12,12,11,11,11,11,10,10,10,10,9,9,9,9};
#define NC ((int)(sizeof celln/sizeof celln[0]))
static void setcell(int k,double*c,double*h){ int b=0; for(int i=0;i<k;i++) b+=6*celln[i]; *c=(b+3*celln[k])/65536.0; *h=4*celln[k]/65536.0; }
static const double tabE[]={0,.005,.01,.015,.02,.025,.03,.035,.04,.045,.05,.06,.07,.08,.09,.1,.1111};
static const double tabA[]={4.3373876799778,4.1923150976,4.0656271019,3.9532127483,3.8522096299,3.7605417632,3.6766541520,3.5993511069,3.5276930182,3.4609278512,3.3984441900,3.2843895301,3.1824009378,3.0902223452,3.0061729127,2.9289667891,2.8500682839};
static const double tabB[]={3.7198572e-05,3.95341e-05,4.18799e-05,4.42500e-05,4.66553e-05,4.91046e-05,5.16055e-05,5.41648e-05,5.67886e-05,5.94827e-05,6.22527e-05,6.80416e-05,7.41983e-05,8.07664e-05,8.77916e-05,9.53225e-05,1.043378e-04};
