*program9.1feb16, missing data;

/* Adapted for Jenner: the original reads &dir\hividu15dec15.dat, an ASCII
   fixed-width extract described in program1.15dec15.sas's codebook (id, idu,
   white, age, cd4, drop, delta, art, t). That file isn't in the repo, so
   this bundle inlines 40 rows of fabricated mock data in the same fixed
   column layout and runs the missingness-simulation / PROC MI / PROC
   MIANALYZE logic unmodified, except PROC MI's NIMPUTE is reduced from
   100 to 10 imputations to keep the run inside Jenner's per-request
   execution budget. The trailing PROC NLMIXED section (a 14-parameter
   nonmonotonic-missingness likelihood with qtol/gtol=1e-12) is not
   included in this bundle -- it's a heavier numerical optimization than
   fits in a single hosted-API request; the missingness-simulation and
   multiple-imputation portion above is the bundle's focus. */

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

*Full data adjusted Cox model (we wish we had the full data);
proc phreg data=a;
	model t*delta(0)=idu white age cd4/rl ties=efron;
	ods select modelinfo censoredsummary fitstatistics parameterestimates;
	title "Full data adjusted Cox model";

*Make some data MAR, you can (and perhaps should) skip this data step at first;
data b;
	set a;
	call streaminit(1); *initiaize a reproducable pseudorandom number stream;
	*expected values in the full data;
	eidu=.377;
	edelta=.497;
	*choose marginal distribution for missing data pattern;
	ep2=.2; ep3=.15; ep4=.05;
	*back-calculate intercepts;
	int4=-log(1/ep4-1);
	int3=-log(1/ep3-1)-log(5)*eidu;
	int2=-log(1/ep2-1)-log(5)*edelta;
	*pattern 4, both missing;
	p4=1/(1+exp(-(int4)));
	*pattern 2,3 one missing;
	p3=1/(1+exp(-(int3+log(5)*idu)));
	p2=1/(1+exp(-(int2+log(5)*delta)));
	*pattern 1, no missing;
	p1=1-p2-p3-p4;
	*draw pattern for each subject;
	pattern=rand("table",p1,p2,p3,p4);
	*set data missing depending on drawn pattern;
	if pattern=2 then idu=.;
		else if pattern=3 then delta=.;
		else if pattern=4 then do; idu=.; delta=.; end;
	if idu>. and delta>. then complete=1; else complete=0;

*Look at observed data, now with missingness (this is what we usually get);
proc means data=b n nmiss mean sum min max;
	var delta t drop idu white age cd4 complete;
	title "Time from 12/6/95 to AIDS or death in WIHS";
proc freq data=b; tables pattern;

*Complete-case Cox model;
proc phreg data=b;
	where complete;
	model t*delta(0)=idu white age cd4/rl ties=efron;
	ods select modelinfo censoredsummary fitstatistics parameterestimates;
	title "Complete-case Cox model";

*MI, assuming MVN;
proc mi data=b seed=3 nimpute=10 out=c;
	var white age cd4 delta idu;
	mcmc; *default is chain=single nbiter=200 niter=100 prior=Jeffreys initial=EM;
proc phreg data=c covout outest=d noprint;
	model t*delta(0)=idu white age cd4/rl;
	by _imputation_;
proc mianalyze data=d;
	modeleffects idu white age cd4;
	title "Multiple imputation";

run; quit; run;
