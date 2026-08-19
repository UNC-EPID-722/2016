******************************************************
* IPTW analysis applied in NAMCS NSAID data
* Alan Brookhart
*
* Adapted for Jenner: the original script reads a.nsaid008 from a
* hardcoded local libname (x:\work\classes\Epid722-2016\Data\NAMCS\NSAID
* in lectures/L04-iptw/iptw_example.sas). That data isn't in the repo, so
* this bundle builds an equivalent `ns` base dataset inline from mock rows
* matching the NAMCS NSAID cohort schema and runs the rest of the
* propensity-score / IPTW logic unmodified.
******************************************************;

options nofmterr;

data ns0;
	input patcode year contanticoag tobacco_imp contsteroids contaspirin
	      arthrtis age male raceblkoth newcox2 pud;
	datalines;
10001 2003 0 0 0 0 1 78 1 0 0 0
10002 2003 1 0 0 0 0 78 1 0 0 0
10003 2001 0 0 0 0 0 75 1 0 0 0
10004 2001 0 1 1 0 0 74 1 0 1 0
10005 2002 0 0 0 0 1 77 0 0 0 0
10006 2001 0 0 0 0 0 74 1 0 0 0
10007 2001 0 0 0 0 1 60 1 0 0 0
10008 2002 0 1 0 0 1 45 0 0 0 0
10009 2003 0 1 0 0 1 72 0 0 1 0
10010 2001 0 0 0 1 0 73 0 0 1 0
10011 2002 0 1 0 0 0 80 0 0 0 0
10012 2001 1 0 0 0 1 71 0 0 0 0
10013 2002 0 1 0 0 1 62 1 0 0 0
10014 2001 0 0 0 0 0 41 0 0 1 0
10015 2003 1 0 1 0 1 79 1 0 1 0
10016 2003 0 0 0 1 1 49 1 0 1 0
10017 2001 0 0 0 0 0 40 1 0 0 0
10018 2002 0 0 0 0 0 62 1 1 0 0
10019 2003 1 0 0 1 0 55 1 0 1 1
10020 2003 0 1 0 1 0 66 1 0 1 0
10021 2003 0 0 0 0 0 54 1 0 0 0
10022 2002 1 0 0 0 1 76 1 1 0 0
10023 2002 0 0 0 0 1 42 0 0 0 0
10024 2002 0 1 0 0 1 62 0 1 0 0
10025 2002 0 0 0 0 1 56 1 0 0 0
10026 2001 0 0 0 0 1 52 1 1 0 0
10027 2001 0 0 0 0 1 52 0 0 1 0
10028 2002 0 0 0 0 1 67 0 0 1 0
10029 2003 0 0 0 0 0 83 1 0 1 0
10030 2003 0 1 1 0 1 43 0 0 1 0
10031 2001 0 0 0 0 0 84 1 0 0 0
10032 2003 0 0 0 0 0 65 0 0 1 0
10033 2003 0 0 0 0 0 81 0 1 0 0
10034 2003 0 1 0 0 0 43 0 0 1 0
10035 2003 0 0 1 0 0 60 1 1 0 0
10036 2003 0 0 0 1 0 56 0 0 0 0
10037 2003 0 1 0 0 1 77 0 0 1 0
10038 2003 1 0 0 0 0 74 0 1 0 0
10039 2001 0 1 0 0 0 63 1 0 0 0
10040 2001 0 0 0 1 0 73 0 0 0 0
;
run;

/*  compute prob of bleed from known model, simulate outcome using logistic regression  */

DATA ns;
   call streaminit(1235);
   SET ns0;
   pbleed=1/(1+exp(-(-6.75 + .6*contanticoag + 1*tobacco_imp + .5*contsteroids +
                    .2*contaspirin + .7*arthrtis + .07*age + .3*male +
                    .02*raceblkoth- .3*newcox2 )));
   bleed=rand("bernoulli",pbleed);   *simulate the observed outcome;
run;


/* explore data, table 1 */

proc means data=ns mean;
	class newcox2;
	var male arthrtis contsteroids contanticoag contaspirin tobacco_imp
				 raceblkoth age ;
run;



/* create propensity score model */

proc logistic data=ns descending;
class newcox2 year;
 model newcox2 = male arthrtis contsteroids contanticoag contaspirin tobacco_imp
				 raceblkoth age ;
 output out=ps_data predicted=ps;
run;


/* Creating PS treatment groups for plotting */

DATA ps_data;
	set ps_data;
	if newcox2 = 1 then treated_ps = ps;
		ELSE treated_ps = .;
	if newcox2 = 0 then untreated_ps = ps;
		else untreated_ps = .;
run;


/* Plot the overlap of the PS distributions by treatment group */

PROC KDE DATA=ps_data;
	UNIVAR untreated_ps treated_ps / PLOTS=densityoverlay;
	TITLE "Propensity score distributions by treatment group";
RUN;


/* compute inverse-probability of treatment weight and SMR weight */

data ps_data;
	set ps_data;
	if newcox2=1 then ps_exp=ps; else ps_unexp=ps;
	iptw=(newcox2/ps) + (1-newcox2)/(1-ps);
	smrw=newcox2+(1-newcox2)*ps/(1-ps);
run;


/* IPT weighted table 1 */

proc means data=ps_data mean;
	class newcox2;
	var male arthrtis contsteroids contanticoag contaspirin tobacco_imp
				 raceblkoth age ;
		weight iptw;
run;


/* SMR weighted table 1 */

proc means data=ps_data mean;
	class newcox2;
	var male arthrtis contsteroids contanticoag contaspirin tobacco_imp
				 raceblkoth age ;
		weight smrw;
run;


/* estimate causal risk difference in the population using IPT-weighted linear regression */

proc genmod data=ps_data desc;
	class patcode;
	model pud=newcox2 /dist=bin link=identity;
	repeated subject=patcode / corr=ind;
	weight iptw;
run;


/* estimate causal risk difference in the population using SMR-weighted linear regression */

proc genmod data=ps_data desc;
	class patcode;
	model pud=newcox2 /dist=bin link=identity;
	repeated subject=patcode / corr=ind;
	weight smrw;
run;
