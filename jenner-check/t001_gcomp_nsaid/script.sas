******************************************************
* G-computation example applied in NAMCS NSAID data
* Xiaojuan Li
*
* Adapted for Jenner: the original script reads a.nsaid008 from a
* hardcoded local libname (C:/Users/xli.AD/Dropbox/Epid722-2015/Data/NAMCS).
* That data isn't in the repo, so this bundle builds an equivalent `ns`
* dataset inline from mock rows matching the NAMCS NSAID cohort schema
* (contanticoag, tobacco_imp, contsteroids, contaspirin, arthrtis, age,
* male, raceblkoth, newcox2) and runs the rest of the script unmodified.
******************************************************;

options nocenter pagesize=60 linesize=80 nodate pageno=1
	compress=yes nofmterr;

data ns;
	input patcode year contanticoag tobacco_imp contsteroids contaspirin
	      arthrtis age male raceblkoth newcox2;
	datalines;
10001 2003 0 0 0 0 1 78 1 0 0
10002 2003 1 0 0 0 0 78 1 0 0
10003 2001 0 0 0 0 0 75 1 0 0
10004 2001 0 1 1 0 0 74 1 0 1
10005 2002 0 0 0 0 1 77 0 0 0
10006 2001 0 0 0 0 0 74 1 0 0
10007 2001 0 0 0 0 1 60 1 0 0
10008 2002 0 1 0 0 1 45 0 0 0
10009 2003 0 1 0 0 1 72 0 0 1
10010 2001 0 0 0 1 0 73 0 0 1
10011 2002 0 1 0 0 0 80 0 0 0
10012 2001 1 0 0 0 1 71 0 0 0
10013 2002 0 1 0 0 1 62 1 0 0
10014 2001 0 0 0 0 0 41 0 0 1
10015 2003 1 0 1 0 1 79 1 0 1
10016 2003 0 0 0 1 1 49 1 0 1
10017 2001 0 0 0 0 0 40 1 0 0
10018 2002 0 0 0 0 0 62 1 1 0
10019 2003 1 0 0 1 0 55 1 0 1
10020 2003 0 1 0 1 0 66 1 0 1
10021 2003 0 0 0 0 0 54 1 0 0
10022 2002 1 0 0 0 1 76 1 1 0
10023 2002 0 0 0 0 1 42 0 0 0
10024 2002 0 1 0 0 1 62 0 1 0
10025 2002 0 0 0 0 1 56 1 0 0
10026 2001 0 0 0 0 1 52 1 1 0
10027 2001 0 0 0 0 1 52 0 0 1
10028 2002 0 0 0 0 1 67 0 0 1
10029 2003 0 0 0 0 0 83 1 0 1
10030 2003 0 1 1 0 1 43 0 0 1
10031 2001 0 0 0 0 0 84 1 0 0
10032 2003 0 0 0 0 0 65 0 0 1
10033 2003 0 0 0 0 0 81 0 1 0
10034 2003 0 1 0 0 0 43 0 0 1
10035 2003 0 0 1 0 0 60 1 1 0
10036 2003 0 0 0 1 0 56 0 0 0
10037 2003 0 1 0 0 1 77 0 0 1
10038 2003 1 0 0 0 0 74 0 1 0
10039 2001 0 1 0 0 0 63 1 0 0
10040 2001 0 0 0 1 0 73 0 0 0
;
run;

*simulate outcome using logistic regression and find prob of bleed;
DATA ns;
   SET ns;
   pbleed=1/(1+exp(-(-6.75 + .6*contanticoag + 1*tobacco_imp + .5*contsteroids +
                    .2*contaspirin + .7*arthrtis + .07*age + .3*male +
                    .02*raceblkoth- .3*newcox2 )));
   call streaminit(1234);
   bleed=rand("bernoulli",pbleed);   *simulate the observed outcome;
run;

proc freq data = ns;
    table bleed;
run;

*********************************************************
* what is E[Y(1)]-E[Y(0)], causal risk difference?
*********************************************************
* Approach 1 - 1) create two copies of the original dataset
               2) set X=1 for the first copy and X=0 for the second copy
               3) predict Y for all observations using the coefficients and X: in first copy, X=1, predict Y which is Y(1), in second copy, X=0, predict Y which is Y(0)
               4) stack the datasets together and analyze using proc genmod modeling pbleed and treatment X
                  or use simple proc means;
DATA ns1;
   SET ns;
   X=1;
   pbleed=1/(1+exp(-(-6.75 + .6*contanticoag + 1*tobacco_imp + .5*contsteroids +
                       .2*contaspirin + .7*arthrtis + .07*age + .3*male +
                       .02*raceblkoth -0.3*X)));  *E[Y(1)];
DATA ns0;
   SET ns;
   X=0;
   pbleed=1/(1+exp(-(-6.75 + .6*contanticoag + 1*tobacco_imp + .5*contsteroids +
                       .2*contaspirin + .7*arthrtis + .07*age + .3*male +
                       .02*raceblkoth -0.3*X)));  *E[Y(0)];
DATA nsf;
   SET ns1 ns0;
RUN;

*to find the causal risk difference E[Y(1)]-E[Y(0)] using proc genmod;
proc genmod data=nsf;
    model pbleed = x /link=identity ;
	title "causal risk difference";
run;
*to find the causal risk ratio E[Y(1)]/E[Y(0)] using proc genmod;
proc genmod data=nsf;
    model pbleed = x /link=log ;
	estimate 'causal risk ratio' x 1;
	title "causal risk ratio";
run;
title;
*or just can use simple proc means;
proc means data=nsf;
     class X;
	 var pbleed;
	 output out=a mean=pbleed;
proc transpose data=a out=a1(rename=(col1=overall col2=pbleed0 col3=pbleed1)) ;
    var pbleed;
data a2;
    set a1;
	RD = pbleed1-pbleed0;
	RR = pbleed1/pbleed0;
proc print data=a2; run;
