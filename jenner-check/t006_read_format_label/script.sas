/*************************************************************
* PROJECT: 			EPID 722 class project
* Task:				Read in class data
* Investigator:
* Programmer:
* Created on:   	2015/12
* Last Revision: 	2016/03/21
* Program:      	sas-read-url.sas
* Output data:		temp data set, dat1
* Note:				reading url in SAS 9.3 does not work with proc import
*
* Adapted for Jenner: the original reads a CSV from
* http://epid722.web.unc.edu/files/2015/11/namcs-class-2016.csv (the course
* server is long retired -- the URL now redirects to nothing). This bundle
* inlines the same 16-column layout (YEAR, patcode, AGE, male, DIABETES,
* HYPLIPID, HTN, newusercat, newuser, white, obese, dbp, sbp, smoke, t,
* delta) as DATALINES instead of FILENAME url + INFILE, and runs the
* PROC FORMAT / LABEL / FORMAT assignment logic unmodified.
*************************************************************/

data WORK.DAT1;
	input
	            YEAR
	            patcode
	            AGE
	            male
	            DIABETES
	            HYPLIPID
	            HTN
	            newusercat
	            newuser
	            white
	            obese
	            dbp
	            sbp
	            smoke
	            t
	            delta
	;
	datalines;
2010 20001 61 1 0 1 1 1 1 1 0 78 132 0 4.821 0
2011 20002 54 0 1 0 1 2 1 1 1 82 141 1 2.113 1
2010 20003 47 1 0 0 0 0 0 1 0 74 122 0 6.302 0
2012 20004 70 0 1 1 1 1 1 0 1 88 150 0 1.045 2
2011 20005 58 1 0 0 0 0 0 0 0 76 128 1 5.590 0
2010 20006 63 0 0 1 0 2 1 1 0 80 136 0 3.207 1
2012 20007 44 1 1 0 1 1 1 0 1 71 118 0 7.114 0
2011 20008 66 0 0 0 0 0 0 1 1 85 145 0 0.812 3
2010 20009 52 1 0 1 0 1 1 0 0 79 130 1 4.478 0
2012 20010 59 0 1 1 1 2 1 1 0 90 155 0 2.965 1
;
run;

proc format;
value newuser	0 = 'not a new user' 1 = 'new user';
value newusercat 0 = 'not a new user' 1 = 'low potency statin' 2 = 'high potency statin';
value delta 0 = 'Administratively censored at 10 years'
	1 = 'Hospitalization for CVD'
	2 = 'All-cause mortality'
	3 = 'Loss to follow-up';
value diabetes	0 = 'Does not have diabetes' 1 = 'Has diabetes';
value htn 0 = 'Does not have hypertension' 1 = 'Has hypertension';
value hyplipid 0 = 'Does not have hyperlipidemia' 1 = 'Has hyperlipidemia';
value white 0 = 'Black/other' 1 = 'White';
value male 0 = 'Female/other' 1 = 'Male';
value obese 0 = 'Not obese' 1 = 'Obese';
value smoke 0 ='not a current smoker' 1 = 'current smoker';
run;

data dat1; set dat1;
label
patcode = 'Patient code'
newuser = 'New statin user'
newusercat = 'New user, stratifying potency'
t = 'Observed time, in years'
delta = 'Outcome status'
diabetes = 'Current diabetes status'
htn = 'Hypertension status'
hyplipid = 'Current hyperlipidemia status'
white = 'Race'
year = 'Calendar year of study entry'
male = 'Gender'
obese = 'Obesity status'
age = 'Patient age, in years'
smoke = 'Current tobacco smoking status'
dbp = 'Diastolic blood pressure'
sbp = 'Systolic blood pressure'
;
format newuser newuser. newusercat newusercat. delta delta. diabetes diabetes.
htn htn. hyplipid hyplipid. white white. male male. obese obese. smoke smoke.;
run; quit;

proc print data=dat1 label;
	var patcode age male newuser newusercat delta t;
run;

proc freq data=dat1;
	tables delta newuser*newusercat;
run;
