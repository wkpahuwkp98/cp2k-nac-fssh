#!/usr/bin/perl
# Original author: Joanna Jankowska, 13 Sep 2016

$state1=9;
$state2=$state1+1;

print "\n";
print "*--------------------------------------------------*\n";
print "*                                                  *\n";
print "*      Welcome to <<< read-nac >>> !               *\n";
print "*                                                  *\n";
print "*--------------------------------------------------*\n";
print "\n\n";

print "   Reading basic data...\n";
&basic_data;

print "   Reading NAC values...\n";
&read_nac;

print "   Printing the results to ' nac.dat '.\n\n";
&print_results;

sub basic_data
{

        $key_ic_num="_im";
        $tmax=0;
	$t=0;

        system ("ls -la > ls_out");
        open(F, "ls_out");
        @file=<F>;
        chomp(@file);
        my @hams = glob("0_Ham_*_im");
        @hams = sort { my($x)=$a=~/0_Ham_(\d+)_im/; my($y)=$b=~/0_Ham_(\d+)_im/; $x <=> $y } @hams;
        foreach $file (@hams) {
                $names[$t]=$file;
                $t++;
        }
        close(F);
	$tmax=$t;
	unlink("ls_out");

}

sub read_nac
{

        $ry2mev =13.60569253*1000;

        for($t=0; $t<$tmax; $t++){
                open(F, "$names[$t]");
                $line = (<F>)[$state1];
                @row=split (/\s+/, $line);

                $nac[$t]=sprintf("%.10f",$row[$state2+1]*$ry2mev);

                close(F);
        }

}

sub print_results
{

        open (F, '>'."nac.dat");
	printf F ("%-5s %13s\n", "#t/fs", "NAC/meV");
        for($t=0; $t<$tmax; $t++){
                printf F ("%-5s %13s \n", $t, $nac[$t]);
        }
        print F "\n";
        close(F);

}
