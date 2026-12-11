#include"immanc.h"
#define BUFFSIZE	256
#define MAXITERATIONS	10000
#define MINITERATIONS 100
#define	MAXGEN		5
#define DEFAULTALPHA	0.05

/* globally defined variables */
long idum=-23; 

/* 
main program for detecting recent migrants among set of populations, based upon genotype data from RFLPs. 
lexicon code borrowed from "dnastat.c", by Eric Minch, Dept. of Genetics, Stanford University 
version 1.3 modifications by B. Rannala, 10/12/97 to obtain Windows Visual C compiler compatibility. 
modifications by J. Mountain, 2/25/98: indication of progress, 
significance level option for power tests, fix of filename read
*/

void main(int argc, char **argv) {

/* Scalars */
	FILE *infile, *outfile;
	int i,ii,m, g,gg,print;
	int ind, pop, mark, all, inds, pops, marks, alls, numGen;
	int countMarks,mixGen,found,fraction; 
	long iterations,iter;
	char buffer[BUFFSIZE], infilename[BUFFSIZE],outfilename[BUFFSIZE], 
	tempinput[BUFFSIZE],temp[BUFFSIZE],comment[101];
	char  *indName, *popName, *markName, *allName;
	double probPopG,probPopGG,probPopMix,LogRatio,LogRatioMix;
	double randomProbg,randomProbgg,randomProbMix;
	double pvalue,pvalueMix,meanpvalue,alpha;
	
/* Vectors */
	int *nalleles,*indpop, *npopinds, geno[2];
	double *randomRatiosGivenG,*randomRatiosGivenGG,*randomRatiosMixGivenG,
	*randomRatiosGivenMix;

/* Matrices */
	int **data,**popData,**count,**indcount,**popinds;
	
/* Tensors*/
	int ***genotype,***absFreq;
	double ***power;
	
/* Structures */
	struct Lexicon *indNames;
	struct Lexicon *popNames;
	struct Lexicon *markNames;
	struct Lexicon *allNames;
	struct Lexicon **allList;
	
	
	do 
	{
		printf("\nName of input file (RETURN for stdin): ");
		gets(infilename);
		if (strlen(infilename))
			infile=fopen(infilename, "r");
		else
			infile=stdin;
		if (infile==NULL)
		  printf("Can't find data file named %s\n", infilename);	
	} while (infile==NULL);
	do 
	{
		printf("Name of output file (RETURN for stdout): ");
		gets(outfilename);
		if (strlen(outfilename))
			outfile=fopen(outfilename, "w");
		else
			outfile=stdout;
		if (outfile==NULL)
			printf("Can't create output file named %s\n", outfilename);

	} while (outfile==NULL);
	print = 0;
	printf("Print out data? ");
	gets(tempinput);
	if (strncmp(tempinput,"y",1)==0 || strncmp(tempinput,"Y",1)==0) 
		print = 1;
	printf("Comment line to be included in output (max 100 characters): ");
	gets(comment);
	printf("Number of generations in past: ");
	gets(tempinput);
	if (strlen(tempinput))
		numGen = atoi(tempinput) + 1;
	else numGen = 1;
	if (numGen > MAXGEN) 
	{
		printf("\n *** Current maximum number of generations is: %d.\n %d generations will be considered.*** \n\n",MAXGEN-1,MAXGEN-1);
		numGen = MAXGEN;
	}
	
	printf("Number of replications: ");
	gets(tempinput);
	if (strlen(tempinput)) 
	{
		iterations = atoi(tempinput);
		if (iterations < MINITERATIONS)
		{
			printf("\n *** Current minimum number of replications is: %d.  %d replications will be carried out. \n\n",MINITERATIONS,MINITERATIONS);
			iterations = MINITERATIONS;
		}
		else if (iterations > MAXITERATIONS)
		{
			printf("\n *** Current maximum number of replications is: %d.  %d replications will be carried out. \n\n",MAXITERATIONS,MAXITERATIONS);
			iterations = MAXITERATIONS;
		}
		
	}
	else
		iterations = MINITERATIONS;
	/* replaced 13 lines below on Oct 2, 1998 */
	printf("Significance level for power tests (default is %8.6f):",DEFAULTALPHA);
	gets(tempinput);
	if (strlen(tempinput))
		alpha = atof(tempinput);
	else
		alpha = DEFAULTALPHA;
	fraction = 1.0/alpha;
	if (fraction > iterations)
	{
		printf("\n Significance level too low given the number of iterations - set to %8.6f \n",DEFAULTALPHA);
		alpha = DEFAULTALPHA;
		fraction = 1.0/alpha;
	}

	/*	printf("Include individual in allele frequency counts (default is yes)?");
	gets(tempinput);
	if (strlen(tempinput))
	{
		if (strncmp(tempinput,"n",1)==0 || strncmp(tempinput,"N",1)==0) 
			exclude = 1;
	}
	else
		exclude = 0;
		
*/

		
/* Allocate structures */
	indNames=initLexicon();
	popNames=initLexicon();
	markNames=initLexicon();
	allNames=initLexicon();
	nalleles=malloc(sizeof(int));
 
	if (outfile != stdout) 
		printf("\n Reading data file ... \n");

/* Count the individuals, populations, loci, and alleles, and build the lexicons */
	inds=pops=marks=alls=0;
	while (fgets(buffer, BUFFSIZE, infile)) if ((strlen(buffer)>1)&&(buffer[0]!='%')) {
		indName=strtok(buffer, " \t");
		ind=getLexWord(indNames, indName);
		inds=maxcomp(ind, inds);
		popName=strtok(NULL, " \t");
		pop=getLexWord(popNames, popName);
		pops=maxcomp(pop, pops);
      		markName=strtok(NULL, " \t");
		if (!(mark=findLexWord(markNames, markName))) {
			mark=getLexWord(markNames, markName);
			marks=maxcomp(mark, marks);
      			nalleles=realloc(nalleles, marks*sizeof(int));
			nalleles[mark-1]=0;
		}
		
		allName=strtok(NULL, " \t");
		memset(temp, 0, BUFFSIZE);
		memmove(temp, markName, strlen(markName));
		temp[strlen(markName)]='*';
		memmove(temp+strlen(markName)+1, allName, strlen(allName));
		temp[strlen(markName)+strlen(allName)+1]=0;
		if (!(all=findLexWord(allNames, temp))) {
			all=getLexWord(allNames, temp);
			alls=maxcomp(all, alls);
       			nalleles[mark-1]++;
		}
				allName=strtok(NULL, " \t\n");
		memset(temp, 0, BUFFSIZE);
		memmove(temp, markName, strlen(markName));
		temp[strlen(markName)]='*';
		memmove(temp+strlen(markName)+1, allName, strlen(allName));
		temp[strlen(markName)+strlen(allName)+1]=0;
		if (!(all=findLexWord(allNames, temp))) {
			all=getLexWord(allNames, temp);
			alls=maxcomp(all, alls);
			nalleles[mark-1]++;
		}

	}
	freeLexicon(allNames);

/* Allocation and Initialization */

	indpop = malloc(inds * sizeof(int));
	genotype = malloc(inds * sizeof(int **));
	data = malloc(inds * sizeof(int *));
	count = malloc(inds * sizeof(int *));
	for (i=0;i<inds;i++) {
		genotype[i] = malloc(marks * sizeof(int *));
		data[i] = malloc(marks * sizeof(int));
		count[i] = malloc(inds * sizeof(int));
		for (m = 0; m< marks; m++) {
			genotype[i][m] = malloc(2 * sizeof(int));
			data[i][m] = 0;
		}	
		for (ii=0; ii<inds; ii++){
			count[i][ii] = 0;
		}		
	}	
	npopinds = malloc(pops * sizeof(int));
	absFreq = malloc(pops * sizeof(int *));
	indcount = malloc(pops * sizeof(int *));
	popinds = malloc(pops * sizeof(int *));
	for (g = 0; g< pops; g++) {
		indcount[g] = malloc(marks * sizeof(int));
		popinds[g] = malloc(inds * sizeof(int));
		absFreq[g] = malloc(marks * sizeof(int *));
		for (m = 0; m< marks;m++)
			absFreq[g][m] = malloc(alls * sizeof(int));
	}	

	/* B.R. cleaned up J.M's sloppy memory allocation */
	randomRatiosGivenG = (double *)malloc((size_t)(iterations+1) * sizeof(double));
	randomRatiosGivenGG = (double *)malloc((size_t)(iterations+1) * sizeof(double));
	randomRatiosMixGivenG = (double *)malloc((size_t)(iterations+1) * sizeof(double));
	randomRatiosGivenMix = (double *)malloc((size_t)(iterations+1) * sizeof(double));


	popData = malloc(pops * sizeof(int *));
	for (g = 0; g< pops; g++) 
		popData[g] = malloc(marks * sizeof(int));	
		
	power = malloc(pops * sizeof(double *));
	for (g=0;g<pops;g++) 
	{
		power[g] = malloc(pops * sizeof(double *));
		for (gg=0;gg<pops;gg++)
			power[g][gg] = malloc(numGen * sizeof(double));	
	}	
		
		
/* Structures */
	allList=malloc(marks*sizeof(struct Lexicon *));
	for (i=0; i<marks; i++)
		allList[i]=initLexicon();

	
/* Read the data */
	rewind(infile);
	while (fgets(buffer, BUFFSIZE, infile)) if ((strlen(buffer)>1)&&(buffer[0]!='%')) {
		indName=strtok(buffer, " \t");
		ind=findLexWord(indNames, indName)-1;
		popName=strtok(NULL, " \t");
		pop=findLexWord(popNames, popName)-1;
		indpop[ind] = pop;
		markName=strtok(NULL, " \t");
		mark=findLexWord(markNames, markName)-1;
		allName=strtok(NULL, " \t");
		all=getLexWord(allList[mark], allName)-1;
		genotype[ind][mark][0] = all;
		allName=strtok(NULL, " \t\n");
		all=getLexWord(allList[mark], allName)-1;
		genotype[ind][mark][1] = all;
		data[ind][mark] = 1;
		
	}
	fclose(infile);
	
/* How many individuals per population?  Which individuals in population? */
	for (g=0;g<pops;g++)
		npopinds[g] = 0;
	for (i=0;i<inds;i++)
		++npopinds[indpop[i]];
	for (g=0;g<pops;g++)
	{
		ii = 0;
		for (i=0;i<inds;i++)
			if (indpop[i] == g)
			{
				popinds[g][ii] = i;
				ii++;
			}
	}		

	fprintf(outfile,"\n%s\n",comment);

	if (outfile != stdout) 
		printf("\n Writing out data ... \n"); 

/* print out data */

	if (print)
	{
	   fprintf(outfile,"\n Data: \n\n        Pop        Ind     Marker             Genotype \n");
	   for (g=0;g<pops;g++)
		for (ii=0;ii<npopinds[g];ii++)
		{
			i = popinds[g][ii];
			for (m = 0; m< marks; m++)
				if (data[i][m])
					fprintf(outfile,"  %10.7s %10.7s %10.7s %10.7s %10.7s\n",lexWord(popNames, g+1),
					lexWord(indNames, i+1), lexWord(markNames, m+1), lexWord(allList[m],
					genotype[i][m][0]+1),lexWord(allList[m],
					genotype[i][m][1]+1)); 
		}
	}
					
	fprintf(outfile,"\n\n ********************************************************************");
	fprintf(outfile,"\n ************ immanc: testing for immigrant ancestry ****************");
	fprintf(outfile,"\n ********************************************************************\n\n");
	fprintf(outfile,"\n\n Analyses of data for %d individuals and %d polymorphisms.", inds, marks);			
	fprintf(outfile,"\n\n Testing for %d generations into the past; %d iterations per test.\n",numGen-1, iterations);			




/* for each population find absolute allele frequencies */
	for (g=0;g<pops;g++)   
		for (m = 0; m< marks; m++) 
		{
			popData[g][m] = 0;
			for (all = 0;all<nalleles[m];all++)
				absFreq[g][m][all] = 0;
			indcount[g][m] = 0;	
			for (ii=0;ii<npopinds[g];ii++) 
			{
				i = popinds[g][ii];
				if (data[i][m]) 
				{
					++indcount[g][m];
					++absFreq[g][m][genotype[i][m][0]];
					++absFreq[g][m][genotype[i][m][1]];
				}
				for (all=0;all<nalleles[m];all++)
					if (indcount[g][m] > 0) 
						popData[g][m] = 1;
			}
		}
	
		
	fprintf(outfile,"\n\n\n ********************************************************************\n\n\n");

	if (outfile != stdout) 
		printf("\n Counting markers and calculating power for population pairs ... \n");

			
	fprintf(outfile,"\n Number of markers per pair of populations \n");
	fprintf(outfile,"\n First population 	Second population	    Markers	");
	


/* for each pair of populations find random dist'n of log (P(g)/P(gg)) values */

	for (g=0;g<pops;g++) 
	{
		int g00,g01,g11;
		
		for (gg=0;gg<pops;gg++) 
		  if (g != gg) 
		  {
		   for (mixGen = 0;mixGen < numGen; mixGen++)
		   {
			 if (outfile != stdout) 
				printf("\n ... populations %6.4s and %6.4s, generation %d ... \n", lexWord(popNames, g+1),lexWord(popNames, gg+1),mixGen);

			 g00 = g01 = g11 = 0;
			 for (iter=0;iter<iterations;iter++)  	  /* generate array of random ratios */
			 {
				randomRatiosGivenG[iter]=randomRatiosGivenGG[iter]=randomRatiosMixGivenG[iter]=
					randomRatiosGivenMix[iter]=0.0;
				countMarks = 0;
				for (m = 0; m< marks; m++) 
				    if (popData[g][m] && popData[gg][m]) 
				    {
				    ++countMarks;
                                    /* generate a random genotype from pop G */
				    getRandomGenotype(geno,absFreq[g][m],nalleles[m],indcount[g][m]);   
				    randomProbg = calcProb(geno,absFreq[g][m],indcount[g][m],nalleles[m]); 
                                    /* prob that genotype from pop G */
				    randomProbgg = calcProb(geno,absFreq[gg][m],indcount[gg][m],nalleles[m]); 
				    /* prob that genotype from pop GG */
				    /* prob that genotype from mixed ancestry */
				    randomProbMix = calcProbMix(geno,absFreq[g][m],absFreq[gg][m],indcount[g][m],indcount[gg][m],nalleles[m]);
				    randomProbMix = randomProbg + pow(0.5,(mixGen-1))*(randomProbMix - randomProbg); 
				    if (randomProbgg >0) 
				       randomRatiosGivenG[iter] += log(1.*randomProbg)-log(randomProbgg); 
				       /* BR changed the log of a ratio to the difference of logs */
				    if (randomProbMix >0) 
				       randomRatiosMixGivenG[iter] += log(1.*randomProbg)-log(randomProbMix);
				       /* BR changed the log of a ratio to the difference of logs */
                                   /* generate a random genotype given pop GG */
				    getRandomGenotype(geno,absFreq[gg][m],nalleles[m],indcount[gg][m]);   
				    randomProbgg = calcProb(geno,absFreq[gg][m],indcount[gg][m],nalleles[m]); 
				    /* prob that genotype from pop GG */
				    randomProbg = calcProb(geno,absFreq[g][m],indcount[g][m],nalleles[m]); 
				    /* prob that genotype from pop G */
				    if (randomProbgg >0) 
				       randomRatiosGivenGG[iter] += log(1.*randomProbg)-log(randomProbgg);
				       /* BR changed the log of a ratio to the difference of logs */
				    /* generate a random genotype given mixture */
				    getRandomGenotypeMix(geno,absFreq[g][m],absFreq[gg][m],nalleles[m],mixGen,indcount[g][m],indcount[gg][m]);   
				    randomProbg = calcProb(geno,absFreq[g][m],indcount[g][m],nalleles[m]);    
				    /* prob that genotype from pop G */							 
				    /* prob that genotype from mixed ancestry */
				    randomProbMix = calcProbMix(geno,absFreq[g][m],absFreq[gg][m],indcount[g][m],indcount[gg][m],nalleles[m]);
						randomProbMix = randomProbg + pow(0.5,(mixGen-1))*(randomProbMix - randomProbg);		  
				    if (randomProbMix >0) 
				       randomRatiosGivenMix[iter] += log(1.*randomProbg)-log(randomProbMix);
				       /* BR changed the log of a ratio to the difference of logs */
					}
			}			
			sort(iterations,randomRatiosGivenG-1); 
			/* since the NR routines use diff. indices */
			sort(iterations,randomRatiosMixGivenG-1); 
			sort(iterations,randomRatiosGivenGG-1); 
			sort(iterations,randomRatiosGivenMix-1); 
			power[g][gg][0] = power[g][gg][mixGen] = 1.0;	
			for (iter=iterations-1;iter>=0;iter--) 
			{
				if (mixGen > 0) 
					if (randomRatiosMixGivenG[iterations/fraction -1] < randomRatiosGivenMix[iter])
						power[g][gg][mixGen] = iter*1./iterations;
				if (randomRatiosGivenG[iterations/fraction -1] < randomRatiosGivenGG[iter])
					power[g][gg][0] = iter*1./iterations;
			}
		  }
		if (g < gg)
			fprintf(outfile,"\n   %10.8s           %10.8s            %10d", lexWord(popNames, g+1),lexWord(popNames, gg+1),countMarks);		
		}		
	} 
	
	
	fprintf(outfile,"\n\n\n ********************************************************************\n\n\n");
	/* print out matrix of power estimates (pop X pop) for each generation of mixture */
	fprintf(outfile,"\n Power of likelihood ratio tests for each pair of populations, significance level = %6.4f",alpha);


	for (mixGen = 0;mixGen < numGen;mixGen++)
	{
		if (mixGen == 0)
			fprintf(outfile,"\n\n Generation 0, (no mixture):\n");
		else fprintf(outfile,"\n\n Mixture generation %d:\n",mixGen);
		for (g = 0;g< pops;g++)
		{
			fprintf(outfile,"\n %5.4s  ",lexWord(popNames, g+1));
			for (gg=0;gg<pops;gg++)
				if (g == gg)
					fprintf(outfile,"    -    ");
				else
					fprintf(outfile," %6.4f  ",power[g][gg][mixGen]);
		}		
	}
	
	fprintf(outfile,"\n\n\n ********************************************************************\n\n\n");

	/* 
	now find, for each individual, the log likelihood ratio and the significance of this	ratio
        must do this for each ind/pop pair, since different sets of loci have been tested 
	*/
	if (outfile != stdout) 
		printf("\n Starting analyses for individuals ... \n");


	fprintf(outfile,"\n Individual     Sample     Source  MixGen  ObsRatio    Alpha      Power*  Markers"); 
        for (mixGen = 0; mixGen<numGen;++mixGen)
	for (g=0;g<pops;g++)  
	{ 
	  if (outfile != stdout) 
		printf("\n Generation %d, population %d ... \n", mixGen,g);
	  for (ii=0;ii<npopinds[g];ii++) 
	    /* *for each individual in each pop */
	    {
	       i = popinds[g][ii];
	       meanpvalue = 0;
	       fprintf(outfile,"\n");	
	       if (outfile != stdout) 
		printf("\n ... individual %10.8s ... \n", lexWord(indNames, i+1));

	       for (gg=0;gg<pops;gg++) 
	       /* for each of other pops, get  log p(g)/p(gg), check significance */
		  if (g != gg) 
		   {
		     LogRatio = LogRatioMix = 0.0;
		     probPopG = probPopGG = probPopMix= 0.0;
		     countMarks = 0;
			for (iter=0;iter<iterations;iter++) 
			randomRatiosGivenG[iter] = randomRatiosGivenGG[iter] = randomRatiosMixGivenG[iter] = randomRatiosGivenMix[iter] = 0.0;
		        for (m = 0; m< marks; m++)
			  if (data[i][m] && popData[gg][m]) 
			     {
				++countMarks;
				/* find P(g) for individual for this set of markers */


				probPopG = calcProb(genotype[i][m],absFreq[g][m],indcount[g][m],nalleles[m]);
				/* find P(gg) for individual for this set of markers */
				probPopGG = calcProb(genotype[i][m],absFreq[gg][m],indcount[gg][m],nalleles[m]);
				if(mixGen>0)
				probPopMix = calcProbMix(genotype[i][m],absFreq[g][m],absFreq[gg][m],indcount[g][m],indcount[gg][m],nalleles[m]);
                /* BR added if statement to avoid taking neg-log when mixGen=0 */
				if(mixGen>0)
					probPopMix = probPopG + pow(0.5,(mixGen-1))*(probPopMix - probPopG);
				LogRatio += log(1.0*probPopG)-log(probPopGG);  
				/* ratio for this individual (i) and pop gg */
	            if(mixGen>0)
				LogRatioMix += log(1.0*probPopG)-log(probPopMix);  
				/* BR changed the log of a ratio to the difference of logs */
				/* ratio for this individual (i) and mixture with pop gg */
				for (iter=0;iter<iterations;iter++) 
				   {
				     /* generate a random genotype given freqs of pop G */
				     found = getRandomGenotype(geno,absFreq[g][m],nalleles[m],indcount[g][m]);   
				     if (!found) fprintf(outfile,"\ni=%d, g=%d, gg=%d, m=%d, absFreq[g][m][0] = %d\n",i,g,gg,m,absFreq[g][m][0]);
				     randomProbg = calcProb(geno,absFreq[g][m],indcount[g][m],nalleles[m]);  
				     /* prob that genotype from pop G */
				     randomProbgg = calcProb(geno,absFreq[gg][m],indcount[gg][m],nalleles[m]); 
				     /* prob that genotype from pop GG */
				     /* find prob that genotype from mixed ancestry */
					 /* BR added if statement to prevent log-neg */
					 if(mixGen>0)
					 {
				     randomProbMix = calcProbMix(geno,absFreq[g][m],absFreq[gg][m],indcount[g][m],indcount[gg][m],nalleles[m]);
				     randomProbMix = randomProbg + pow(0.5,(mixGen-1))*(randomProbMix - randomProbg); 
					 }
				     if (randomProbg > 0) 
				       randomRatiosGivenG[iter] += log(1.*randomProbg)-log(randomProbgg);
				     if ((randomProbg > 0)&&(mixGen>0)) /* BR added check to prevent log-neg */ 
				       randomRatiosMixGivenG[iter] += log(1.*randomProbg)-log(randomProbMix);
				     /* generate a random genotype given pop GG */
				     found = getRandomGenotype(geno,absFreq[gg][m],nalleles[m],indcount[gg][m]);   
				     if (!found) fprintf(outfile,"\n g=%d, gg=%d, m=%d, absFreq[gg][m][0]= %d,indcount[gg][m]=%d\n",g,gg,m,absFreq[gg][m][0],indcount[gg][m]);
				     randomProbgg = calcProb(geno,absFreq[gg][m],indcount[gg][m],nalleles[m]); 
				     /* prob that genotype from pop GG */
				     randomProbg = calcProb(geno,absFreq[g][m],indcount[g][m],nalleles[m]); 
				     /* prob that genotype from pop G */
				     if (randomProbg > 0) 
				       randomRatiosGivenGG[iter] += log(1.*randomProbg)-log(randomProbgg);
				       /* BR changed the log of a ratio to the difference of logs */
				     /* generate a random genotype given mixture */
				     /* BR added if to prevent log-neg */
					 if(mixGen>0)
					 {				     
				     getRandomGenotypeMix(geno,absFreq[g][m],absFreq[gg][m],nalleles[m],mixGen,indcount[g][m],indcount[gg][m]);   
				     randomProbg = calcProb(geno,absFreq[g][m],indcount[g][m],nalleles[m]);
				     /* prob that genotype from pop G */
				     /* prob that genotype from mixed ancestry */
				     randomProbMix = calcProbMix(geno,absFreq[g][m],absFreq[gg][m],indcount[g][m],indcount[gg][m],nalleles[m]);
				     randomProbMix = randomProbg + pow(0.5,(mixGen-1))*(randomProbMix - randomProbg); 
				     if (randomProbg > 0) 
				       randomRatiosGivenMix[iter] += log(1.*randomProbg)-log(randomProbMix);
				       /* BR changed the log of a ratio to the difference of logs */
				      }
				       }
				     }

		     sort(iterations,randomRatiosGivenG-1); 
		     /* since the NR routines use diff. indices */
					sort(iterations,randomRatiosMixGivenG-1); 
					sort(iterations,randomRatiosGivenGG-1); 
					sort(iterations,randomRatiosGivenMix-1); 
						
					pvalue = power[g][gg][0] = pvalueMix = power[g][gg][mixGen] = 1.0;	
					for (iter=iterations-1;iter>=0;iter--) 
					{
						if (LogRatio < randomRatiosGivenG[iter])
							pvalue = iter*1./iterations;
						if (LogRatioMix < randomRatiosMixGivenG[iter])
							pvalueMix = iter*1./iterations;
						if (randomRatiosGivenG[iterations/fraction -1] < randomRatiosGivenGG[iter])
							power[g][gg][0] = iter*1./iterations;
						if (randomRatiosMixGivenG[iterations/fraction -1] < randomRatiosGivenMix[iter])
							power[g][gg][mixGen] = iter*1./iterations;
					}		
					fprintf(outfile,"\n");
					if (mixGen == 0) 
						fprintf(outfile,"%10.8s %10.8s %10.8s      %d    %7.4f    %7.4f    %7.4f     %d",lexWord(indNames, i+1),lexWord(popNames, g+1),lexWord(popNames, gg+1), mixGen,LogRatio,pvalue,power[g][gg][0],countMarks);
					else
						fprintf(outfile,"%10.8s %10.8s %10.8s      %d    %7.4f    %7.4f    %7.4f     %d",lexWord(indNames, i+1),lexWord(popNames, g+1),lexWord(popNames, gg+1), mixGen,LogRatioMix,pvalueMix,power[g][gg][mixGen],countMarks);		
					meanpvalue += pvalue;
/* find 5th and 1st percentiles for random ratio drawn from G */

					if (mixGen == 0) 
					{
						if (LogRatio < randomRatiosGivenG[iterations/100 -1]) 
							fprintf(outfile,"  **");
						else if (LogRatio < randomRatiosGivenG[iterations/20 -1]) 
							fprintf(outfile,"  *");
					} 
					else
					{
						if (LogRatioMix < randomRatiosMixGivenG[iterations/100 -1]) 
							fprintf(outfile,"  **");
						else if (LogRatioMix < randomRatiosMixGivenG[iterations/20 -1]) 
							fprintf(outfile,"  *");
					}
				}	
				meanpvalue = 1.0*meanpvalue/(pops-1);
/* jm's debugging? */		/*  fprintf(outfile,"\n Average p value for individual %d: %6.4f ",i,meanpvalue); */
		}
	}
	
	fprintf(outfile, "\n\n * Significance level for power tests is: %6.4f\n",alpha);
	
	fprintf(outfile,"\n\n\n ********************************************************************");
	fprintf(outfile,"\n ****************** end of output for immanc ************************");
	fprintf(outfile,"\n ********************************************************************\n\n");
								
	  if (outfile != stdout) 
		printf("\n\n\n Immanc has completed its run successfully. \n\n\n");
        errorloop();

}


/* Calculate the probability of observing a particular genotype, given the allele counts of a sample */

double calcProb (int geno[2],int *absFreq, int npopinds, int nalleles)
{
	double prob;		
/* jm's debugging? */    /* printf("\n absfre0 =%6d, absfre1 =%6d, nalleles = %6d, npopinds = %d", absFreq[geno[0]],absFreq[geno[1]],nalleles,npopinds); */
	if (geno[0] == geno[1])
		prob = (absFreq[geno[0]]+1./nalleles+1)*(absFreq[geno[0]]+1./nalleles)/((2.*npopinds+2)*(2.*npopinds+1));
	else
		prob = 2.*(absFreq[geno[0]]+1./nalleles)*(absFreq[geno[1]]+1./nalleles)/((2.*npopinds+2)*(2.*npopinds+1));

	return(prob);
}

/* Calculate the probability of observing a particular genotype, given the allele counts of two samples.  
The genotype is assumed to include one allele from one population, and one allele from the other. */

double calcProbMix (int geno[2], int *absFreqG, int *absFreqGG, int npopindsG, int npopindsGG, int nalleles)
{
	double prob;

	if (geno[0] == geno[1])
	{
		prob = (absFreqG[geno[0]]+1./nalleles)*(absFreqGG[geno[0]]+1./nalleles)/((2.*npopindsG+1)*(2.*npopindsGG+1));
	}
	else
	{
		prob = ((absFreqG[geno[0]]+1./nalleles)*(absFreqGG[geno[1]]+1./nalleles) + (absFreqG[geno[1]]+1./nalleles)*(absFreqGG[geno[0]]+1./nalleles))/(1.*(2.*npopindsG+1)*(2.*npopindsGG+1));
	}
		
	return(prob);
}


/* Generate a random genotype given the allele counts of a sample */
 
int getRandomGenotype(int genotype[2],int *absFreq, int nalleles,int npopinds) 

{
	int i,ii,found,geno[2];
	double randomNum,cum1,cum2;
	
	found = 0;
	randomNum = ran1(&idum);
	cum1 = cum2 = 0;
			
	for (i = 0;i<nalleles;i++) 
		for (ii=i;ii<nalleles;ii++) 
	{
			if (!found)   
			{
				cum1 = cum2;
				geno[0] = i;
				geno[1] = ii;	
				cum2 += calcProb(geno,absFreq,npopinds,nalleles);
/* printf("\n freq[%d] = %d, freq[%d] = %d, cum1 = %10.6f, cum2 = %10.6f, randomNum = 
%6.4f nalleles = %d \n",i,absFreq[i],ii,absFreq[ii],cum1,cum2,randomNum, nalleles);	*/
				if (randomNum >= cum1 && randomNum < cum2) 
				{
					genotype[0] = i;
					genotype[1] = ii;
					found = 1;
				}	
			}
	}		
	if (!found) printf("\n freq[%d] = %d, freq[%d] = %d, cum1 = %10.6f, cum2 = %10.6f, randomNum = %6.4f nalleles = %d \n",i-1,absFreq[i-1],ii-1,absFreq[ii-1],cum1,cum2,randomNum, nalleles);	
	if (!found) {printf("\n\n NO GENOTYPE FOUND!!! randomNum = %6.4f \n\n",randomNum); errorloop();}
	return(found);
}

/* Generate a random genotype given the allele counts of two populations.  One allele is chosen from one sample, while the other is chosen from the second population */ 

void getRandomGenotypeMix(int genotype[2],int *absFreqG,int *absFreqGG, int nalleles, int mixGen,int npopindsG,int npopindsGG)
{
	int i,ii,found,geno[2];
	double randomNum,cum1,cum2,probGeno,probGenoMix;
	
		
	found = 0;				
	randomNum = ran1(&idum);
	cum1 = cum2 = 0;
			
	for (i = 0;i<nalleles;i++) 
		for (ii=i;ii<nalleles;ii++) 
	{
			if (!found)   
			{
				cum1 = cum2;
				geno[0] = i;
				geno[1] = ii;	
				probGeno = calcProb(geno,absFreqG,npopindsG,nalleles);
				if (mixGen > 0) 
				{
					probGenoMix = calcProbMix(geno,absFreqG,absFreqGG,npopindsG,npopindsGG,nalleles);	
					cum2 += probGeno + pow(0.5,(mixGen-1))*(probGenoMix - probGeno);
				}
				else 
					cum2 += probGeno;	
				if (randomNum >= cum1 && randomNum < cum2) {
					genotype[0] = i;
					genotype[1] = ii;
/*	printf("\n\n freq[%d] = %10.6f, freq[%d] = %10.6f, cum1 = %10.6f, cum2 = %10.6f, randomNum = 
%6.4f \n\n",i,freq[i],ii,freq[ii],cum1,cum2,randomNum);	*/
					found = 1;
				}	
			}
	}		
	if (!found) {printf("\n\n NO GENOTYPE FOUND!!! randomNum = %6.4f \n\n",randomNum); errorloop();}
}

int maxcomp(int i,int j)
{
if(i>j){return(i);}
else if(i<=j){return(j);}
}

void errorloop()
  { 
  char a[]="junk";
  while(strcmp(a,"quit")!=0)
      {
	printf("\ntype \"quit\" to close program>>  ");
	scanf("%s",a);
      }
    exit(8);
  }














