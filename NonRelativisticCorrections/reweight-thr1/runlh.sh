#!/bin/bash




echo 'Runs the LH analysis on all event files of the form pwgevents-????.lhe'

prg=../../lhef_analysis

for file in pwgevents-????.lhe
do
log=log`echo $file | sed 's/pwgevents// ; s/lhe//'`log
echo $file | $prg > $log &
done

wait

for W in W1 W2 W3 W4 W5 W6 W7 W8 W9 W10 W11
do
mergedata 1 pwgLHEF_analysis-00??-$W.top -o pwgLHEF_analysis-$W.top > mergedata-$W.log 2>&1 &
done

wait

for W in W1 W2 W3 W4 W5 W6 W7 W8 W9 W10 W11
do
    case $W in
	W1) tag=ithr33 ;;
	W2) tag=ithr0 ;;
	W3) tag=ithr1 ;;
	W4) tag=ithr2 ;;
	W5) tag=ithr3 ;;
	W6) tag=ithr4 ;;
	W7) tag=ithr6 ;;
	W8) tag=ithr34 ;;
	W9) tag=ithr35 ;;
	W10) tag=ithr33-coulombscale0p5 ;;
	W11) tag=ithr33-coulombscale2 ;;
    esac
    mv pwgLHEF_analysis-$W.top pwgLHEF_analysis-$tag.top 
    echo pwgLHEF_analysis-$tag.top | ../ScaleColumns
done

