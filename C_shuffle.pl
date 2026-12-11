#! /usr/bin/perl 

use warnings;
use strict;
use List::Util 'shuffle';

## overall description: do z-statistics for C-terminal motifs/k-mers in a genome

# variables:
my $inputfile = []; # Genome (protein sequences) to be investigaed, should contain one sequence per line (each line will be processed as one sequence)
my $outputfile = []; # "\t" separated C-termini of the genome in one line, first line is the genome under investigation, subsequent lines are position specific frequency adjusted randomised sequence "C-termini", same number as in the investigated genome
my $droelf = 100; # number of randomised "genomes" ("randomes") small for training purposes, should be large once its running
my $INFOfile = []; # file with motif tally and z-statistics
my $inputline = []; # current line
my @Splitline = []; # chomped and "\t" splitted current line
my $i = 0; # number of sequences in the investigated genome
my $lineend = []; # C-terminus of the current sequence
my $lastCh = []; # last character of the current sequence ("\*" or last residue)
my $firstCh = []; # first character of the current sequence ("m" or other residue)
my $complete = "no"; # indicates whether a sequence is complete (starts with "m" and ends with "\*" if $star is "yes", oterwise only starts with "m", can be "yes", "m_omly", "no")
my $ncomplete = 0; # number of complete or "m_only" (if $star is "no") sequences in the genome
my $ncompleteN = 0; # number of ($complete eq "m_only") sequences in the genome
my $j = 5; # lengh of C-terminal sequence part, default is 5 (4 residues plus stop codon), stop codon ist skipped if $star is "no"
my $k = 3; # lengh of sequence tags (k-mers), default is three (tripeptides)
my $star = []; # indicates weather the complete sequences of the genome contain '\*' marked C-termini (answer 'yes' or 'no', 'q' to quit)
my $testfile = []; # file that contains the retention motifs to be counted (one motif per line)
my $l = 0; # number of retention motifs to be counted
my @kdels = []; # retention motifs to be counted
my $kdel = []; # current kdel
my $h = []; # helping counter for loop iterations, contains max index for first dimension of @positions array of arrays after the array is loaded
my $seqs = 0; # max index for second dimension of @positions array of arrays, corresponds to number of protein sequences in the genome that are analysed
my @positions = []; # arrays of occuring residues, arranged by positions (array of arrays)
my @current = []; # array of occuring residues at a certain position, used to shuffle each position separately
my @positions_out = []; # position specific arrays of occuring residues, shuffeled and ready to be used for writeing via shift 
my $f = []; # helping counter for loop iterations @positions first dimension
my $s = []; # helping counter for loop iterations @positions second dimension
my $e = 0;  # number of lines in $outputfile, should equal 1 after the genome is analysed and $droelf in the end

my $nretention_g = 0; # number of identified retention motifs in the investigated genome
my $vretention_g = 0; # number of different kdel varinats identified in the investigated genome
my %retentionhash_g = (); # counts for the different retention motifs
my $nretrieval_g = 0; # number of identified retrieval motifs in the investigated genome
my %retrievalhash_g = (); # counts for the different retrieval motifs
my $vretrieval_g = 0; # number of different retrieval motifs occuring in the investigated genome
my $npts1_g = 0; # number of identified PTS1 signals in the investigated genome
my @kmerhash_g = []; # array of hashes with counts for the occuring k-mers
my @vkmer_g = []; # number of different k-mers at a certain position
my @nretention_s = []; # number of identified retention motifs in the in the randomised sequences, iterations in first dimension
my @vretention_s = []; # # number of different kdel varinats identified in the randomised sequences, iterations in first dimension
my %retentionhash_s = (); # # counts for the different retention motifs in the randomised sequences, iterations in last dimension
my @nretrieval_s = []; # number of identified retrieval motifs in the randomised sequences, iterations in first dimension
my %retrievalhash_s = (); # counts for the different retrieval motifs in the randomised sequences, iterations in last dimension
my @vretrieval_s = []; # number of different retrieval motifs occuring in the randomised sequences, iterations in first dimension
my @npts1_s = []; # number of identified PTS1 signals in the randomised sequences, iterations in first dimension
my @kmerhash_s = []; # array of hashes with counts for the occuring k-mers in the randomised sequences, iterations in last dimension
my @vkmer_s = []; # # array of arrays with number of different k-mers at a certain position in the randomised sequences, positions in first dimension, iterations in second dimension

my $nretention_am = 0; # arithmetic mean of identified retention motifs in each of the $droelf randomised genomes
my $vretention_am = 0; # arithmetic mean of different kdel varinats identified in each of the $droelf randomised genomes
my %retentionhash_am = (); # arithmetic means of counts for the different retention motifs in each of the $droelf randomised genomes
my $nretrieval_am = 0; # arithmetic mean of identified retrieval motifs in each of the $droelf randomised genomes
my %retrievalhash_am = (); # arithmetic means of counts for the different retrieval motifs in each of the $droelf randomised genomes
my $vretrieval_am = 0; # arithmetic mean of different retrieval motifs occuring in each of the $droelf randomised genomes
my $npts1_am = 0; # arithmetic mean of identified PTS1 signals in each of the $droelf randomised genomes
my @kmerhash_am = []; # array of hashes with arithmetic means of counts for the occuring k-mers in each of the $droelf randomised genomes
my @vkmer_am = []; # arithmetic mean of different k-mers at a certain position in each of the $droelf randomised genomes

my $nretention_psd = 0; # population standard deviation of identified retention motifs in the randomised genomes
my $vretention_psd = 0; # population standard deviation of different kdel varinats identified in the randomised genomes
my %retentionhash_psd = (); # population standard deviation for counts for the different retention motifs in the randomised genomes
my $nretrieval_psd = 0; # population standard deviation of identified retrieval motifs in the randomised genomes
my %retrievalhash_psd = (); # population standard deviation for counts for the different retrieval motifs in the randomised genomes
my $vretrieval_psd = 0; # population standard deviation of different retrieval motifs occuring in the randomised genomes
my $npts1_psd = 0; # population standard deviation of identified PTS1 signals in the randomised genomes
my @kmerhash_psd = []; # array of hashes with population standard deviations of counts for the occuring k-mers
my @vkmer_psd = []; # population standard deviation of different k-mers at a certain position in the randomised genomes

my $nretention_z = 0; # z-score of identified retention motifs in the randomised genomes
my $vretention_z = 0; # z-score of different kdel varinats identified in the randomised genomes
my %retentionhash_z = (); # z-scores for counts for the different retention motifs in the randomised genomes
my $nretrieval_z = 0; # z-score of identified retrieval motifs in the randomised genomes
my %retrievalhash_z = (); # z-scores for counts for the different retrieval motifs in the randomised genomes
my $vretrieval_z = 0; # z-score of different retrieval motifs occuring in the randomised genomes
my $npts1_z = 0; # z-score of identified PTS1 signals in the randomised genomes
my @kmerhash_z = []; # array of hashes with z-scores of counts for the occuring k-mers
my @vkmer_z = []; # z-score of different k-mers at a certain position in the randomised genomes
my $zcut = 0; # z-score cut-off (absolute value) for printout of k-mer statistics into INFO file
my $nundefined=0; # number of z-scores with value "undefined", used to evaluate if $droelf is suficiently high
my $retentioncloud; # filename for output file to generate tag clouds
my $retrievalcloud; # filename for output file to generate tag clouds

# open file with input genome (ask for "\*" at sequence ends, adjust length of extracted C-terminus accordingly) and output files:
if(scalar(@ARGV)==0){
    print("Please type the name of the file that contains the genome (protein sequences) to be investigaed, should contain one sequence per line (each line will be processed as one sequence) ('.txt', specify without file extension)\n");
    $inputfile=<stdin>;
}
elsif(scalar(@ARGV)==1){$inputfile=$ARGV[0];
}
else{print("Failed to find '\$inputfile', usage 'perl C_shuffle.pl \$inputfile' ('.txt', specify without file extension)\n ");
}
chomp($inputfile);

$outputfile=($inputfile."_out.txt"); # filename for output file with extracted C-termini in first line and "C-termini" of randomes in subsequent lines 
$INFOfile=($inputfile."_info.txt"); # filename for output file with counts and statistics
$retentioncloud=($inputfile."_retentioncloud.txt"); # filename for output file to generate tag clouds
$retrievalcloud=($inputfile."_retrievalcloud.txt"); # filename for output file to generate tag clouds
$inputfile=($inputfile.".txt");

open(GENOME,"<$inputfile") or die ("unable to open ".$inputfile.", please check filename\n");
open(SHUFFLE_WRITE,">$outputfile") or die ("unable to open ".$outputfile.", please create file\n");
open(INFO,">$INFOfile") or die ("unable to open ".$INFOfile.", please create file\n");
print("file with genome (protein sequences) to be investigaed is ".$inputfile."\n");
print INFO ("file with genome (protein sequences) to be investigaed is ".$inputfile."\n");
print("file with (randomised) C-termini is ".$outputfile."\n");
print INFO ("File with (randomised) C-termini is ".$outputfile."\n");
print("file with results is ".$INFOfile."\n");

print("Do the complete sequences of the genome have '\*' marked C-termini? (answer 'yes' or 'no', 'q' to quit)\n");
    $star=<stdin>;
    chomp($star);
if($star eq "yes"){
    print("only sequences starting with 'm' and ending with '\*' are counted\n");
    print INFO ("only sequences starting with 'm' and ending with '\*' are counted\n");
}
elsif($star eq "no"){
    print("only sequences starting with 'm' are counted\n");
    print INFO ("only sequences starting with 'm' are counted\n");
    $j=$j-1
}
elsif($star eq "q"){die ("C_shuffle.pl died upon 'q' input to the '\*' question\n");
}
else{die ("C_shuffle.pl died due to undefined input upon '\*' question\n");
}

# open and read file with retention motifs to be counted:
print("Please type the name of the file that contains the retention motifs to be counted (one motif per line, four residues plus '\*', no rdundant motifs, '.txt', specify without file extension)\n");
    $testfile=<stdin>;
    chomp($testfile);
    $testfile=($testfile.".txt");
open(KDEL,"<$testfile") or die ("unable to open ".$testfile."\n");
print INFO ("file with retention motifs to be counted is ".$testfile."\n");
print("file with retention motifs to be counted is ".$testfile."\n");

while($kdel=<KDEL>){
    chomp($kdel);
    $l++;
    @kdels[($l-1)]=substr($kdel,0,4);
    print ("I just read pattern ".$l.": ".@kdels[($l-1)]."\n");
}
print ("\n".$l." retention motifs to be counted read from ".$testfile."\n");
print INFO ("\n".$l." retention motifs to be counted read from ".$testfile."\n");

# read geome, write complete C-termini (without '\*') in "\t" separated line, load position specific arrays depending on the value of $star skip check for C-terminal completeness:
$inputline=<GENOME>; # discard first line of genome file (wich contains file info instead of sequence)
chomp($inputline);
print INFO ("first line from the genome file is '".$inputline."'\n");

while($inputline=<GENOME>){ # while loop through the genome file
    chomp($inputline);
    $i++;
    # print ("\nI currently read line ".$i); #for diagnostc reasons, should be skipped in standard runs
    $lineend=substr($inputline,(-$j),$j);
    $lastCh=substr($inputline,-1);
    $firstCh=substr($inputline,0,1);
    if($lastCh eq "\*" and lc($firstCh) eq "m"){
        $complete="yes";
        $ncomplete++;
    }
    elsif(lc($firstCh) eq "m"){
        $complete="m_only";
        $ncompleteN++;
    }
    else{
    $complete="no";
    }
    if($star eq "yes"){
        if($complete eq "yes"){
#            print SHUFFLE_WRITE (substr($lineend,(-$j),($j-1))."\t"); # writing (for diagnostic reasons, will finally be acomplished by printing out @positions)
            for ($h=0;$h<=($j-2);$h++){ # loading arrays
                push(@{$positions[$h]}, substr($lineend,(-($j-$h)),1));
            }
        }
    }
    if($star eq "no"){
        if($complete eq "m_only"){
#            print SHUFFLE_WRITE (substr($lineend,(-$j),$j)."\t"); # writing (for diagnostic reasons, will finally be acomplished by printing out @positions)
            for ($h=0;$h<=($j-1);$h++){ # loading arrays
                push(@{$positions[$h]}, substr($lineend,(-($j-$h)),1));
            }
        }
    }
} # end of while loop through the genome file
# print SHUFFLE_WRITE ("\n"); # new line (writing for diagnostic reasons, will finally be acomplished by printing out @positions)
close(GENOME);

# printing complete sequence count
print INFO ("genome contains ".$i." sequence(s), ".$ncomplete." of wich start with 'm' and end with '\*', ".$ncompleteN." sequence(s) start with 'm' but do(es) not end with '\*'\n");

# print C-termini, shuffle @positions, write shuffled C-termini in lines, $droelf time(s) 
if($star eq "yes"){
    $seqs=($ncomplete-1); # max index of second dimension in positions array
    $h=($j-2); # max index of first dimension in positions array
}
elsif($star eq "no"){
    $seqs=($ncompleteN-1); # max index of second dimension in positions array
    $h=($j-1); # max index of first dimension in positions array
}
else{die ("C_shuffle.pl died due to undefined number of genome sequences or undefined number of C-terminal positions\n");
}
# print ("'\$seqs' is '".$seqs."', '\$h' is '".$h."', first element of '\@positions' is '".$positions[0][0]."'"); # diagnstic print statement

#for ($s=0;$s<=$seqs;$s++){ # two for loops through @positions array of arrays
#    for ($f=0;$f<=$h;$f++){
#        print SHUFFLE_WRITE ($positions[$f][$s]);
#    }
#    print SHUFFLE_WRITE ("\t");
#} # end the loops trough @positions
#print SHUFFLE_WRITE ("\n");

foreach $f (0..$#positions){
    @{$positions_out[$f]}=@{$positions[$f]};
}
for (my $g=0;$g<=$droelf;$g++){ # for loop to repeat $droelf time(s) 
    foreach $s (0..@{$positions_out[$h]}-1){
        foreach $f (0..$#positions_out){
            print SHUFFLE_WRITE (shift(@{$positions_out[$f]}));
        }
        print SHUFFLE_WRITE ("\t");
    }
    print SHUFFLE_WRITE ("\n");
    foreach $f (0..$#positions){
        @{$positions_out[$f]}=shuffle(@{$positions[$f]});
    }
} # end of for loop to repeat $droelf time(s) 
close(SHUFFLE_WRITE); # Writing file handle closed, new file handle for reading lines introduced later

# do tally of first line, load hashes with occuring motifs (keys) and counts (values) and array of hashes with k-mers at a certain position (ending with "_g" for "genome")
open(SHUFFLE_READ,"<$outputfile") or die ("unable to open ".$outputfile.", please create file\n"); # reading the original and shuffled C-termini
$inputline=<SHUFFLE_READ>; # first line contains original genome
$e++;
chomp($inputline);
@Splitline=split(/\t/,$inputline);
foreach my $pos ($k..scalar(@positions)){ # setting @vkmer_g values to 0, to allow later increas by "++" command 
        $vkmer_g[$pos]=0;
}
foreach my $d (0..$#Splitline){
    foreach my $c (0..$#kdels){
        if(lc($Splitline[$d]) eq lc($kdels[$c])){
            $nretention_g++;
            if(defined $retentionhash_g{lc($Splitline[$d])}){
                $retentionhash_g{lc($Splitline[$d])}++;
            }
            else{
                $retentionhash_g{lc($Splitline[$d])}=1;
                $vretention_g++;
            }
        }
    }
    if(lc(substr($Splitline[$d],-4,2)) eq lc("KK")){
        $nretrieval_g++;
        if(defined $retrievalhash_g{lc($Splitline[$d])}){
            $retrievalhash_g{lc($Splitline[$d])}++;
        }
        else{
            $retrievalhash_g{lc($Splitline[$d])}=1;
            $vretrieval_g++;
        }
    }
    if(lc(substr($Splitline[$d],-3)) eq lc("SKL")){
        $npts1_g++;
    }
    foreach my $pos ($k..scalar(@positions)){
        if(defined $kmerhash_g[$pos]{lc(substr($Splitline[$d],-$pos,$k))}){
            $kmerhash_g[$pos]{lc(substr($Splitline[$d],-$pos,$k))}++;
        }
        else{
            $kmerhash_g[$pos]{lc(substr($Splitline[$d],-$pos,$k))}=1;
            $vkmer_g[$pos]++;
        }
    }
}


# then build new counters and hashes (ending with "_s" for "shuffled") , with added dimension of $droelf elements for each count or hash key, each element=0, then loop through original counts and hashes with motifs and K-mers, ++ if identified

for (my $g=0;$g<$droelf;$g++){ # for loop to repeat $droelf time(s) 
    # next line fed into @Splitline
    $inputline=<SHUFFLE_READ>; 
    $e++;
    chomp($inputline);
    @Splitline=split(/\t/,$inputline); 
    # reset counts:
    $nretention_s[$g]=0; # number of identified retention motifs in the current randomised set
    $vretention_s[$g]=0; # number of different kdel varinats identified in the current randomised set
    foreach my $key (sort keys %retentionhash_g){
        $retentionhash_s{$key}[$g]=0;
    }
    $nretrieval_s[$g]=0; # number of identified retrieval motifs in the current randomised set
    foreach my $key (sort keys %retrievalhash_g){
        $retrievalhash_s{$key}[$g]=0;
    }
    $vretrieval_s[$g]=0; # number of different retrieval motifs occuring in the current randomised set
    $npts1_s[$g]=0; # number of identified PTS1 signals in the current randomised set
    foreach my $pos ($k..scalar(@positions)){
        $vkmer_s[$pos][$g]=0;
        foreach my $key (sort keys %{$kmerhash_g[$pos]}){
            $kmerhash_s[$pos]{$key}[$g]=0;
        }
    }
# walk through @Splitline
    foreach my $d (0..$#Splitline){
        foreach my $c (0..$#kdels){
            if(lc(substr($Splitline[$d],-4,4)) eq lc($kdels[$c])){
                $nretention_s[$g]++;
                if(defined $retentionhash_s{lc(substr($Splitline[$d],-4,4))}[$g]){
                    if($retentionhash_s{lc(substr($Splitline[$d],-4,4))}[$g]==0){
                        $retentionhash_s{lc(substr($Splitline[$d],-4,4))}[$g]++;
                        $vretention_s[$g]++;
                    }
                    else{
                        $retentionhash_s{lc(substr($Splitline[$d],-4,4))}[$g]++;
                    }
                }
                else{
                    $vretention_s[$g]++;
                }
            }
        }
        if(lc(substr($Splitline[$d],-4,2)) eq lc("KK")){
            $nretrieval_s[$g]++;
            if(defined $retrievalhash_s{lc(substr($Splitline[$d],-4,4))}[$g]){
                if($retrievalhash_s{lc(substr($Splitline[$d],-4,4))}[$g]==0){
                    $retrievalhash_s{lc(substr($Splitline[$d],-4,4))}[$g]++;
                    $vretrieval_s[$g]++;
                }
                else{
                    $retrievalhash_s{lc(substr($Splitline[$d],-4,4))}[$g]++;
                }
            }
            else{
                $vretrieval_s[$g]++;
            }
        }
        if(lc(substr($Splitline[$d],-3)) eq lc("SKL")){
            $npts1_s[$g]++;
        }
        foreach my $pos ($k..scalar(@positions)){
            if(defined $kmerhash_s[$pos]{lc(substr($Splitline[$d],-$pos,$k))}[$g]){
                if($kmerhash_s[$pos]{lc(substr($Splitline[$d],-$pos,$k))}[$g]==0){
                    $kmerhash_s[$pos]{lc(substr($Splitline[$d],-$pos,$k))}[$g]++;
                    $vkmer_s[$pos][$g]++;
                }
                else{
                    $kmerhash_s[$pos]{lc(substr($Splitline[$d],-$pos,$k))}[$g]++;
                }
            }
            else{
                $vkmer_s[$pos][$g]++;
            }
        }
    } # end of for loop through @Splitline
} # end of for loop to repeat $droelf time(s)


# calculate means, standard deviations and z-scores for each counter (number and variety of retention motifs, KKxx* and SKL*) and counts in hashes (exclude the real counts for means and standard deviations) 
sub am{ # subroutine for arithmetic mean
    my $sum=0;
    my $am="undefined";
    if(scalar(@_)==0){
        die ("empty array passed to suboutine am\n");
    }
    if(scalar(@_)==1){
        print ("subroutine am calculates arithmetic mean of one element of \@_; there is no sense in doing this, please check\n");
    }
    foreach my $count (@_){
        $sum=$sum+$count;
    } # end foreach
    $am=$sum/scalar(@_);
    return $am;
} # end subroutine

sub psd{ # subroutine for population standard deviation
    my $sum=0;
    my $am="undefined";
    my $psd="undefined";
    my $squareerrorsum=0;
    if(scalar(@_)==0){
        die ("empty array passed to suboutine psd\n");
    }
    if(scalar(@_)==1){
        print ("subroutine psd calculates population standard deviation of one element of \@_; there is no sense in doing this, please check\n");
    }
    if(scalar(@_)==2){
        print ("subroutine psd calculates population standard deviation of two elements of \@_; there is no sense in doing this, please check\n");
    }
    foreach my $count (@_){
    $sum=$sum+$count;
    } # end foreach
    $am=$sum/scalar(@_);
    foreach my $count (@_){
    $squareerrorsum=$squareerrorsum+(($count-$am)**2);
    } # end foreach
    $psd=sqrt($squareerrorsum/scalar(@_));
    return $psd;
} # end subroutine

# assigning arithmetic means, population standard deviations and z-scores

$nretention_am=am(@nretention_s); 
$nretention_psd=psd(@nretention_s);
if($nretention_psd>0){
    $nretention_z=(($nretention_g-$nretention_am)/$nretention_psd);
}
else{
    $nretention_z="undefined";
    $nundefined++;
}

$vretention_am=am(@vretention_s); 
$vretention_psd=psd(@vretention_s);
if($vretention_psd>0){
    $vretention_z=(($vretention_g-$vretention_am)/$vretention_psd);
}
else{
    $vretention_z="undefined";
    $nundefined++;
}

foreach my $key (sort keys %retentionhash_g){
    $retentionhash_am{$key}=am(@{$retentionhash_s{$key}}); 
    $retentionhash_psd{$key}=psd(@{$retentionhash_s{$key}});
    if($retentionhash_psd{$key}>0){
        $retentionhash_z{$key}=(($retentionhash_g{$key}-$retentionhash_am{$key})/$retentionhash_psd{$key});
    }
    else{
        $retentionhash_z{$key}="undefined";
        $nundefined++;
    }
}

$nretrieval_am=am(@nretrieval_s); 
$nretrieval_psd=psd(@nretrieval_s);
if($nretrieval_psd>0){
    $nretrieval_z=(($nretrieval_g-$nretrieval_am)/$nretrieval_psd);
}
else{
    $nretrieval_z="undefined";
    $nundefined++;
}

$vretrieval_am=am(@vretrieval_s); 
$vretrieval_psd=psd(@vretrieval_s);
if($vretrieval_psd>0){
    $vretrieval_z=(($vretrieval_g-$vretrieval_am)/$vretrieval_psd);
}
else{
    $vretrieval_z="undefined";
    $nundefined++;
}

foreach my $key (sort keys %retrievalhash_g){
    $retrievalhash_am{$key}=am(@{$retrievalhash_s{$key}}); 
    $retrievalhash_psd{$key}=psd(@{$retrievalhash_s{$key}});
    if($retrievalhash_psd{$key}>0){
        $retrievalhash_z{$key}=(($retrievalhash_g{$key}-$retrievalhash_am{$key})/$retrievalhash_psd{$key});
    }
    else{
        $retrievalhash_z{$key}="undefined";
        $nundefined++;
    }
}

$npts1_am=am(@npts1_s); 
$npts1_psd=psd(@npts1_s);
if($npts1_psd>0){
    $npts1_z=(($npts1_g-$npts1_am)/$npts1_psd);}
else{
    $npts1_z="undefined";
    $nundefined++;
}

foreach my $pos ($k..scalar(@positions)){
    foreach my $key (sort keys %{$kmerhash_g[$pos]}){
        $kmerhash_am[$pos]{$key}=am(@{$kmerhash_s[$pos]{$key}}); 
        $kmerhash_psd[$pos]{$key}=psd(@{$kmerhash_s[$pos]{$key}});
        if($kmerhash_psd[$pos]{$key}>0){
            $kmerhash_z[$pos]{$key}=(($kmerhash_g[$pos]{$key}-$kmerhash_am[$pos]{$key})/$kmerhash_psd[$pos]{$key});
        }
        else{
            $kmerhash_z[$pos]{$key}="undefined";
            $nundefined++;
        }
    }
    $vkmer_am[$pos]=am(@{$vkmer_s[$pos]}); 
    $vkmer_psd[$pos]=psd(@{$vkmer_s[$pos]});
    if($vkmer_psd[$pos]>0){
        $vkmer_z[$pos]=(($vkmer_g[$pos]-$vkmer_am[$pos])/$vkmer_psd[$pos]);
    }
    else{
        $vkmer_z[$pos]="undefined";
        $nundefined++;
    }
}

# Print results into INFO File
print INFO ($e." lines with C-termini checked from ".$outputfile.", original genome in first line plus ".$droelf." position spcecific randomised 'genomes' (dubbed 'randomes'), the resulting counts are:\n");
print INFO ("category/motif\toffset\tcount in input genome\tarithmetic mean of counts in ".$droelf." randomes\tpopulation standard deviation of counts in ".$droelf." randomes\tresulting z-score\n");
print INFO ("number of sequence(s) with retention motif(s)\t-4\t".$nretention_g."\t".sprintf("%.3f", $nretention_am)."\t".sprintf("%.3f", $nretention_psd)."\t".sprintf("%.3f", $nretention_z)."\n");
print INFO ("number of different retention motif(s) occuring in the genome\t-4\t".$vretention_g."\t".sprintf("%.3f", $vretention_am)."\t".sprintf("%.3f", $vretention_psd)."\t".sprintf("%.3f", $vretention_z)."\n");
print INFO ("number of sequence(s) with retrieval motif(s)\t-4\t".$nretrieval_g."\t".sprintf("%.3f", $nretrieval_am)."\t".sprintf("%.3f", $nretrieval_psd)."\t".sprintf("%.3f", $nretrieval_z)."\n");
print INFO ("number of different retrieval motif(s) occuring in the genome\t-4\t".$vretrieval_g."\t".sprintf("%.3f", $vretrieval_am)."\t".sprintf("%.3f", $vretrieval_psd)."\t".sprintf("%.3f", $vretrieval_z)."\n");
print INFO ("number of sequence(s) with pts1 motif(s)\t-3\t".$npts1_g."\t".sprintf("%.3f", $npts1_am)."\t".sprintf("%.3f", $npts1_psd)."\t".sprintf("%.3f", $npts1_z)."\n");
foreach my $key (sort {$retentionhash_g{$b} <=> $retentionhash_g{$a}} keys %retentionhash_g){
    print INFO (uc($key)."\*\t-4\t".$retentionhash_g{$key}."\t".sprintf("%.3f", $retentionhash_am{$key})."\t".sprintf("%.3f", $retentionhash_psd{$key})."\t".sprintf("%.3f", $retentionhash_z{$key})."\n");
}
foreach my $key (sort {$retrievalhash_g{$b} <=> $retrievalhash_g{$a}} keys %retrievalhash_g){
    print INFO (uc($key)."\*\t-4\t".$retrievalhash_g{$key}."\t".sprintf("%.3f", $retrievalhash_am{$key})."\t".sprintf("%.3f", $retrievalhash_psd{$key})."\t".sprintf("%.3f", $retrievalhash_z{$key})."\n");
}
foreach my $pos ($k..scalar(@positions)){
    print INFO ("number of different ".$k."-mers occuring at given offset\t-".$pos."\t".$vkmer_g[$pos]."\t".sprintf("%.3f", $vkmer_am[$pos])."\t".sprintf("%.3f", $vkmer_psd[$pos])."\t".sprintf("%.3f", $vkmer_z[$pos])."\n");
}
foreach my $pos ($k..scalar(@positions)){
    foreach my $key (sort {$kmerhash_g[$pos]{$b} <=> $kmerhash_g[$pos]{$a}} keys %{$kmerhash_g[$pos]}){
        if($kmerhash_z[$pos]{$key} ne "undefined"){
            if(abs($kmerhash_z[$pos]{$key})>=$zcut){
                print INFO (uc($key)."\t-".$pos."\t".$kmerhash_g[$pos]{$key}."\t".sprintf("%.3f", $kmerhash_am[$pos]{$key})."\t".sprintf("%.3f", $kmerhash_psd[$pos]{$key})."\t".sprintf("%.3f", $kmerhash_z[$pos]{$key})."\n");
            }
        }
    }
}
if($nundefined>0){
    print INFO ($nundefined." z-score(s) remain(s) undefined, higher number of randomisation iterations is therefore recomended, currently ".$droelf." randomes are counted\n");
    print ("\n".$nundefined." z-score(s) remain(s) undefined, higher number of randomisation iterations is therefore recomended, currently ".$droelf." randomes are counted\n");
}

#printing files for Tag cloud generation:
open(RETENTIONCLOUD,">$retentioncloud") or die ("unable to open ".$retentioncloud."\n");
open(RETRIEVALCLOUD,">$retrievalcloud") or die ("unable to open ".$retrievalcloud."\n");
foreach my $key (sort {$retentionhash_g{$b} <=> $retentionhash_g{$a}} keys %retentionhash_g){
    print RETENTIONCLOUD (uc($key).":");
    my $permileage=sprintf("%.0f", ($retentionhash_g{$key}/$nretention_g)*1000); 
    print RETENTIONCLOUD ($permileage.":");
    if(abs($retentionhash_z{$key})>=3){
        print RETENTIONCLOUD ("000000\n");
    }
    elsif(abs($retentionhash_z{$key})>=2){
        print RETENTIONCLOUD ("333333\n");
    }
    elsif(abs($retentionhash_z{$key})>=1){
        print RETENTIONCLOUD ("666666\n");
    }
    else{
        print RETENTIONCLOUD ("999999\n");
    }
}
foreach my $key (sort {$retrievalhash_g{$b} <=> $retrievalhash_g{$a}} keys %retrievalhash_g){
    print RETRIEVALCLOUD (uc($key).":");
    my $permileage=sprintf("%.0f", ($retrievalhash_g{$key}/$nretrieval_g)*1000); 
    print RETRIEVALCLOUD ($permileage.":");
    if(abs($retrievalhash_z{$key})>=3){
        print RETRIEVALCLOUD ("000000\n");
    }
    elsif(abs($retrievalhash_z{$key})>=2){
        print RETRIEVALCLOUD ("333333\n");
    }
    elsif(abs($retrievalhash_z{$key})>=1){
        print RETRIEVALCLOUD ("666666\n");
    }
    else{
        print RETRIEVALCLOUD ("999999\n");
    }
}
close(RETENTIONCLOUD);
close(RETRIEVALCLOUD);

# final cleanup:
print INFO ("\nThank you for using C_shuffle.pl, please contact ansgar.gruber\@uni-konstanz.de with any question concerning the program :-\)");
print ("\nInformation written to ".$INFOfile."\n");
print("\nThank you for using C_shuffle.pl, please contact ansgar.gruber\@uni-konstanz.de with any question concerning the program :-\)");
close(INFO);