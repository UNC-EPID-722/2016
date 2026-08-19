*program4.19jan16, Bayes;

/* Adapted for Jenner: the original reads &dir\hividu15dec15.dat, an ASCII
   fixed-width extract described in program1.15dec15.sas's codebook (id, idu,
   white, age, cd4, drop, delta, art, t). That file isn't in the repo, so
   this bundle inlines 40 rows of fabricated mock data in the same fixed
   column layout and runs the PROC FREQ / data-augmentation Bayes logic
   unmodified. The trailing MCMC section (PROC GENMOD's BAYES statement)
   and its ODS graphics trace plot are not included in this bundle. */

*Set some options;
options nocenter pagesize=60 linesize=80 nodate pageno=1;

*Read fixed-width data (same column layout as hividu15dec15.dat);
data a;
	input id 1-4 idu 6 white 8 age 10-11 cd4 13-16 drop 18 delta 20 @22 art 6.3 @29 t 6.3;
	datalines;
   1 0 1 43  279 0 0      .  8.224
   2 1 1 50  470 0 1  1.515  3.754
   3 0 1 33  826 0 1  5.901  8.620
   4 1 0 23  348 1 0      .  0.455
   5 1 0 37  707 0 1      .  1.617
   6 0 1 50  766 0 0      .  6.188
   7 1 1 55  362 0 1  0.416  6.390
   8 1 1 43  803 0 0      .  6.325
   9 1 0 42  148 1 0      .  0.901
  10 0 0 30  509 0 1      .  7.419
  11 1 0 22  321 0 0      .  2.300
  12 1 1 27  102 0 0      .  2.968
  13 0 1 40  273 0 1      .  3.161
  14 0 1 53  805 0 1  0.728  1.190
  15 1 0 35  427 0 1  0.836  1.111
  16 0 0 36   62 0 1  0.429  1.502
  17 1 1 39  261 0 1  0.446  0.859
  18 1 1 53  792 0 0      .  9.618
  19 0 0 44  529 0 0      .  4.069
  20 0 1 27  306 0 1  0.377  0.775
  21 1 0 25  202 0 0      .  7.555
  22 0 1 53  435 0 0      .  9.837
  23 1 0 38   81 0 0      .  3.771
  24 1 1 45  565 1 0      .  3.293
  25 1 0 32  149 0 0      .  8.480
  26 0 1 40  326 0 0      .  8.421
  27 1 1 26  665 0 0      .  4.411
  28 0 1 29  522 0 1  3.034  6.296
  29 1 0 34  890 0 0      .  4.893
  30 0 0 43   79 0 0      .  9.880
  31 0 0 50  235 0 0      .  9.679
  32 1 0 52  698 0 0      .  8.311
  33 1 1 49   57 0 1      .  4.132
  34 1 0 33  366 0 0      .  8.111
  35 1 0 52  778 0 1      .  6.390
  36 0 0 45  623 0 0      .  9.152
  37 0 1 27  146 0 1  1.313  9.144
  38 1 0 26  521 0 0      .  6.594
  39 1 0 47  228 0 0      .  3.658
  40 1 0 32   52 0 0      .  1.304
;
run;

*Simplify to a binary outcome, delta;
proc freq data=a;
	tables idu*delta;
	title "Injection drug use by AIDS or death";

*ML by genmod;
proc genmod data=a desc;
	model delta=idu/d=b;
	ods select modelinfo modelfit parameterestimates;
	title "ML by genmod procedure";

*Bayes by data augmentation, normal prior on b1, prior 95% CI 1/2, 2;
data priorb1;
	int=0;
	or=exp(0);
	v=.3536**2;
	f=400; *f=2/v*s**2; *f set large to ensure asymptotics;
	s=sqrt(f/(2/v));
	pair=1; idu=1/s; delta=1; offset=-log(or)/s; output; idu=0; delta=0; offset=0; output;
	pair=2; idu=0; delta=1; offset=0; output; idu=1/s; delta=0; offset=-log(or)/s; output;
proc genmod data=priorb1 desc;
	freq f;
	model delta=int idu/d=b noint offset=offset;
	ods select modelinfo modelfit parameterestimates;
	title "Prior for b1 by data augmentation";
data a;
	set a;
	int=1;
	f=1;
	offset=0;
data both;
	set a priorb1;
proc genmod data=both desc;
	freq f;
	model delta=int idu/d=b noint offset=offset;
	ods select modelinfo modelfit parameterestimates;
	title "Posterior for b1 by data augmentation";

run; quit; run;
