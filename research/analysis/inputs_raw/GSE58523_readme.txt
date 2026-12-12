##Summary:

The B6 mouse strain was created more than 10 years ago on a mixed CBA/B6 background but the number of backcrosses on the B6 background was not known and was certainly not sufficient to remove all traces of CBA genome. 
We then concluded that the  B6  genome of our in vitro samples was contaminated by traces of CBA sequences.
We decided to remove 37,985 JF1 SNPs from our analysis (we explain this in the publication)

##Data processing:

For each JF1-B6 SNP position, the number of Read Bases was encoded in mpileup format with precise depth of coverage (SAMtools mpileup 0.1.18, with the -BQ0 -d10000000 option). Then, pileup2base (https://github.com/riverlee/pileup2base, Jiang River Li) was used to parse SAMtools pileup files to get the numbers of JF1 and B6 bases at each SNP position on each strand.
The JF1-B6 SNPs were annotated using the annotate_variation.pl script (Annovar), after the UCSC refFlat file containing the 11 mitochondrial genes was converted to a refGene file. Allele-specific sense read bases were summed across a gene; SNPs belonging to 2 different genes were summed across a new feature created by concatenating the names of the two genes.
 
##Filtering parameters;     

The /in vivo/ samples were derived from pure JF1 and pure C57BL/6 mice while the /in vitro/ samples were from reciprocal crosses between JF1 and a C57BL/6 transgenic strain that expressed GFP under the control of the Pou5f1 promoter. 
The latter mouse strain was created more than 10 years ago on a mixed CBA/B6 background but the number of backcrosses on the B6 background was not known and was certainly not sufficient to remove all traces of CBA genome. 
We then concluded that the  B6  genome of our /in vitro/ samples was contaminated by traces of CBA sequences. We also noted rare pure DBA sequences, for which we have no explanation (not shown). 
Since we could not determine with confidence whether these genes were either 100% JF1 or bi-allelic JF1 and CBA or DBA at these conflicting SNPs, we decided to remove them from our analysis.
  
We first retrieved the SNPs between the CBA/J or DBA/2J and C57BL/6 strains at the Sanger Institute (ftp://ftp-mouse.sanger.ac.uk/REL-1211-SNPs_Indels/). 
We then pooled all the allele-specific sense read bases that had been counted for the 12 in vitro samples (BJ1 and JB6, d0, d12 and d21) and looked at the JF1 SNPs where the JF1 base was identical to the CBA and/or DBA base. 
Out of these 37,985 JF1 SNPs where JF1=CBA or DBA and covered by a least one read in the /in vitro/ pool, we sorted out those where the B6 sequence was barely detectable (<10%) and the  JF1  (= CBA and/or DBA) sequence was >40%; 
finally, out of these 12,720 SNPs, we considered only those that were covered by more than 50 reads in the in vitro pool. At the end, 6,252 JF1=CBA and/or DBA SNPs were considered to be located in parts of the C157BL/B6 genome that were indeed CBA or DBA sequences. 
These 6,252 SNPs were removed from the former table of 12,508,968 JF1-B6 SNPs and all the in vitro and in vivo samples were re-analyzed as described above.

##Supplementary_files_format_and_content: 

The *withoutContamination.xls data files contain raw counts (but not for all JF1 SNP positions).
For each JF1 SNP position, we count allele-specific sense read bases.

txt file with one column for gene description (geneSymbol | NCBI gene ID | strand). 
The next columns correspond to the number of covered SNP by gene (NumberOfSNP). 
Then, for each biological sample, 2 columns give the number of allele-specific sense read bases from each parent (maternal or paternal).
