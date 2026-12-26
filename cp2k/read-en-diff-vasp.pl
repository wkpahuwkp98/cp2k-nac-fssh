#!/usr/bin/perl
# Original author: Joanna Jankowska, 13 Sep 2016

$state1=9;
$state2=$state1+1;

print "\n";
print "*--------------------------------------------------*\n";
print "*                                                  *\n";
print "*      Welcome to <<< read-en-diff >>> !           *\n";
print "*                                                  *\n";
print "*--------------------------------------------------*\n";
print "\n\n";

print "   Reading basic data...\n";
&basic_data;

print "   Reading en values...\n";
&read_en;

print "   Printing the results to ' en-diff.dat '.\n\n";
&print_results;

sub basic_data
{

        $key_ic_num="_re";
        $tmax=0;
	$t=0;

        system ("ls -la > ls_out");
        open(F, "ls_out");
        @file=<F>;
        chomp(@file);
        my @hams = glob("0_Ham_*_re");
        @hams = sort { my($x)=$a=~/0_Ham_(\d+)_re/; my($y)=$b=~/0_Ham_(\d+)_re/; $x <=> $y } @hams;
        foreach $file (@hams) {
                $names[$t]=$file;
                $t++;
        }
        close(F);
	$tmax=$t;
	unlink("ls_out");

}

sub read_en
{

	$ry2ev =13.60569253;

	for($t=0; $t<$tmax; $t++){
		open(F, "$names[$t]");
		$line=(<F>)[$state1];
                @row1=split(/\s+/, $line);
		close(F);

                open(F, "$names[$t]");
                $line=(<F>)[$state2];
                @row2=split(/\s+/, $line);
                close(F);

		$en[$t][0]=sprintf("%.6f", $row1[$state1+1]*$ry2ev);
		$en[$t][1]=sprintf("%.6f", $row2[$state2+1]*$ry2ev);
                $en[$t][2]=sprintf("%.6f", $en[$t][1]-$en[$t][0]);
	}

}

sub print_results
{

	open (F, '>'."en-diff.dat");
	printf F ("%-5s %12s %12s %10s\n", "#t/fs", "#State1/eV", "#State2/eV", "#BG/eV");
	for($t=0; $t<$tmax; $t++){
		printf F ("%-5s %12s %12s %10s\n", $t, $en[$t][0], $en[$t][1], $en[$t][2]);
	}
	print F "\n";
	close(F);

}
