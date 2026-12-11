#! /usr/bin/perl 

use warnings;
use strict;

# extracts 5 last characters from a list of sequences and writes C-termini of complete sequences into an output file

my $inputline;
my $i=0; #number of tested input sequences
my $lineend;
my $lastCh;
my $firstCh;
my $complete;
my $ncomplete=0;
my $input;
my $FASTAout;
my $INFOfile;
my $SEQUENCE_inputfile;
my $k=0; #number of C-termini actually identified
my %Chash=();
my $key;

print("The input file should contain the sequences in lines, each line will be treated as one sequence, the first line will be ignored.\n");

if(scalar(@ARGV)==0){
    print("Please type the name of the file that shall be searched ('.txt', specify without file extension)\n");
    $input=<stdin>;
}
elsif(scalar(@ARGV)==1){$input=$ARGV[0];
}
else{print("Failed to identify filename in ".@ARGV.", usage 'perl FASTA_split.pl \$SEQUENCE_inputfile' ('.txt', specify without file extension)\n ");
}
chomp($input);
#command-line arguments
$SEQUENCE_inputfile=($input.".txt");
$FASTAout=($input."_Ctermini.txt");
$INFOfile=($input."_Ctally.txt");

open(IN,"<$SEQUENCE_inputfile") or die ("unable to open ".$SEQUENCE_inputfile.", please check filename\n");
open(OUT,">$FASTAout") or die ("unable to open ".$FASTAout.", please create file\n");
open(INFO,">$INFOfile") or die ("unable to open ".$INFOfile.", please create file\n");

print("Input file is ".$SEQUENCE_inputfile."\n");
print("File with C-termini in FASTA format is ".$FASTAout."\n");
print("File with information is ".$INFOfile."\n");

$inputline=<IN>;
while($inputline=<IN>){
    chomp($inputline);
    $i++;
#    print ("\nI currently read line ".$i);
    $lineend=substr($inputline,-5);
    $lastCh=substr($inputline,-1);
    $firstCh=substr($inputline,0,1);
    if($lastCh eq "*" and lc($firstCh) eq "m"){
        $ncomplete++;
        if(defined $Chash{lc($lineend)}){
            $Chash{lc($lineend)}++;
        }
        else{
        $Chash{lc($lineend)}=1;
        $k++
        }
        print OUT (">".$i."\n".substr($lineend,0,4)."\n");
    }
}

print ("\n".$i." lines checked from ".$input."\n");
print INFO ($i." lines checked from ".$input."\n");
print INFO ($ncomplete." complete sequences with stop codon and initial ATG\n");
print INFO ($k." different C-termini, these were:\n");
foreach $key (sort keys %Chash) {
    print INFO (uc($key)." found ".$Chash{$key}." times\n");
}
print INFO ("\nThank you for using C_Tally.pl, please contact ansgar.gruber\@uni-konstanz.de with any question concerning the program :-\)");
print ("\nInformation written to ".$INFOfile."\n");

close(IN);
close(OUT);
close(INFO);