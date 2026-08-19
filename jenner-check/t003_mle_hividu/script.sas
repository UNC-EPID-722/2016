*program3.19jan16, maximum likelihood;

/* Adapted for Jenner: the original reads &dir\hividu15dec15.dat, an ASCII
   fixed-width extract described in program1.15dec15.sas's codebook (id, idu,
   white, age, cd4, drop, delta, art, t). That file isn't in the repo, so
   this bundle inlines 40 rows of fabricated mock data in the same fixed
   column layout. Runs PROC FREQ / LOGISTIC / GENMOD / NLMIXED (plain and
   penalized-prior) unmodified, with records=1164 (the real course
   cohort's size, used to scale the penalty term) adapted to 40 to match
   this bundle's mock cohort. The middle "profile ML" section (a
   `by b1;` GENMOD + `ods output modelfit=` + SGPLOT/EXPAND derivative
   chain) is not included: it depends on Jenner's PROC GENMOD ODS OUTPUT
   losing the BY variable under BY processing, a separately-filed engine
   gap, not a limitation of this bundle's data. */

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

*ML by logistic;
proc logistic data=a desc;
	model delta=idu;
	ods select modelinfo fitstatistics parameterestimates;
	title "ML by logistic procedure";

*ML by genmod;
proc genmod data=a desc;
	model delta=idu/d=b;
	ods select modelinfo modelfit parameterestimates;
	title "ML by genmod procedure";

*ML by nlmixed;
proc nlmixed data=a;
	parms b0 b1 0;
	mu=1/(1+exp(-(b0+b1*idu)));
	logl=delta*log(mu)+(1-delta)*log(1-mu);
	model delta~general(logl);
	ods select specifications fitstatistics parameterestimates;
	title "ML by nlmixed procedure";

*penalized ML, laplace prior;
data a2;
	set a;
	m=0; *prior log OR;
	r=1/8; *prior precision;
	records=40;
proc nlmixed data=a2;
	parms b0 b1 0;
	mu=1/(1+exp(-(b0+b1*idu)));
	logl=(log(mu)*delta+log(1-mu)*(1-delta))-0.5*r*(b1-m)**2/records;
	model delta~general(logl);
	ods select specifications fitstatistics parameterestimates;
	title "Penalized ML, Laplace prior";
*NOTE: # records is needed because SAS applies the penalty to each record;
*WARNING: Disregard  generated  CI;

*penalized ML, near-dogmatic prior;
data a2;
	set a;
	m=0; *prior log OR;
	r=10000; *prior precision;
	records=40;
proc nlmixed data=a2;
	parms b0 b1 0;
	mu=1/(1+exp(-(b0+b1*idu)));
	logl=(log(mu)*delta+log(1-mu)*(1-delta))-0.5*r*(b1-m)**2/records;
	model delta~general(logl);
	ods select specifications fitstatistics parameterestimates;
	title "Penalized ML, near-dogmatic prior";
*NOTE: # records is needed because SAS applies the penalty to each record;
*WARNING: Disregard  generated  CI;

run; quit; run;
