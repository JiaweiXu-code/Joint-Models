libname pro ".";

data nore_jmest1;
input estimate StandardError;
datalines;
-0.3858 0.2625
-0.5397 0.2496
-0.4389 0.1869
-0.115 0.2079
-0.4064 0.2365
-0.231 0.1985
-0.3118 0.1513
-0.455 0.1781
-0.5998 0.1246
-0.644 0.1881
-0.4259 0.184
-0.3896 0.1332
-0.4119 0.2119
-0.2873 0.1577
-0.46 0.0992
-0.4755 0.0902
-0.6129 0.2551
-0.7302 0.2399
-0.3508 0.1844
-0.3311 0.2264
-0.2432 0.1885
-0.4888 0.1698
-0.548 0.1978
-0.5179 0.2534
-0.6804 0.1453
-0.543 0.0954
-0.1147 0.0796
-0.4425 0.1737
-0.1516 0.1007
-0.2392 0.1634
;
run;

data nore_jmest;
set nore_jmest1;
order = ceil(_n_/4000);
run;

   data pro.nore_powerJM;
    set nore_jmEst;
    by order;

	retain power;
	if first.order then power = 0;
	power+(cdf('normal',-estimate/StandardError)>0.95);

	if last.order;
     power=power/4000;
   run; 

