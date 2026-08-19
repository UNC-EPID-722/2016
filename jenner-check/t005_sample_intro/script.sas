/* Program: sample-intro.sas
   Purpose: Show SAS code from EPID 700 R intro slides
   Input data: exdat.csv (simulated exdat data set from R)
   Output data: NA

   Date: 2016/01/24
   Authors: Code copied from EPID 700 Fall 2015 class by Xiaojuan Li (L25_R Data management.pdf)

   Adapted for Jenner: the original reads example.exdat via PROC IMPORT from
   a hardcoded local .dbf file (c:\temp\exdat.dbf) that isn't in the repo.
   This bundle builds the same four-column exdat shape (var1 binary outcome,
   var2 "female"/"male", var3 small positive numeric, var4 numeric filler)
   inline instead, and runs every @knitr section from the original
   unmodified. Section3's `where var1>=10` threshold is adapted to
   `where var1>=1` since var1 is binary here (it's also the DIST=bin
   response in section8's PROC GENMOD, so it can't simultaneously range
   past 10 -- the original slides show each section as an independent
   snippet against a fuller dataset, not one continuous pipeline). */

LIBNAME example (work);

data example.exdat;
	input var1 var2 $ var3 var4;
	datalines;
1 female 3.2 12
0 male 5.1 9
1 female 1.8 15
0 female 6.4 7
1 male 2.9 11
0 male 4.5 8
1 female 7.2 14
0 male 3.3 10
1 female 5.9 6
0 male 2.1 13
;
run;

PROC PRINT DATA = example.exdat (OBS=10);
RUN; quit;


PROC CONTENTS DATA = example.exdat;
RUN; quit;


data exdata1; set example.exdat(drop=var1);*Could also use KEEP;
RUN;

DATA exdata1;
SET example.exdat;
WHERE var1 >=1; *IF var1 >=1;
RUN;

DATA exdata1;
SET example.exdat;
FORMAT var4 var1 var2 var3;
RUN;

PROC FREQ DATA = example.exdat;
TABLES var1;
TABLES var1*var2;
TABLES var1*var2*var3;
RUN;

DATA exdat2;
SET exdata1;
IF var2 = "female" THEN var2n= "yes";
ELSE IF var2 = "male" THEN var2n= "no";
RUN;

DATA exdat2;
SET exdata1;
IF 0<var3 <=5 THEN var3class=1;
ELSE IF 5<var3 <=6 THEN var3class=2;
ELSE IF 6<var3 THEN var3class=3;
RUN;

PROC GENMOD DATA=example.exdat DESCENDING;
class var2;
MODEL var1=var2 var3/DIST=bin LINK=logit;
*ESTIMATE 'var2 label' var2 1/EXP;
RUN;

data example.exdat; set example.exdat; id=_n_; run;
PROC GENMOD DATA=example.exdat;
CLASS id var2;
MODEL var1=var2 var3/DIST=poisson LINK=log;
REPEATED SUBJECT=id/TYPE=ind;
*ESTIMATE 'var2 label' var2 1 /EXP;
RUN; quit;
