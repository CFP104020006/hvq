#!/bin/bash

> Timings.txt




ncores=128
nprocesses=128

if ! [ $# = 1 ]
then
    echo 'call with one argument, either thr2 or std'
    echo 'exiting ...'
    exit -1
fi


# if called as: "runpar.sh thr2" use thr2 program
case a$1 in
    athr2) echo run thr2 in `pwd`; PROG=../../pwhg_main-tdecrevise-thr2 ;;
    *)     echo run std  in `pwd`; PROG=../../pwhg_main-tdecrevise ;;
esac


# the following function limits the number of subprocesses
# to be not larger than the number of cores specified by the
# user

function limit_procs {
    while [ `jobs -p | wc -w` -gt $ncores ]
    do
	sleep 1
    done
}

# two stages of importance sampling grid calculation
for igrid in 1 2
do

(echo -n st1 xg$igrid ' ' ; date ) >> Timings.txt

cat powheg.input-save | sed "s/xgriditeration.*/xgriditeration $igrid/ ; s/parallelstage.*/parallelstage 1/" > powheg.input

for i in `seq $nprocesses`
do
    echo $i | $PROG > run-st1-xg$igrid-$i.log 2>&1 &
    limit_procs
done
wait

done



# compute NLO and upper bounding envelope for underlying born comfigurations
cat powheg.input-save | sed 's/parallelstage.*/parallelstage 2/ ' > powheg.input
(echo -n st2 ' ' ; date ) >> Timings.txt
for i in `seq $nprocesses`
do
    echo $i | $PROG > run-st2-$i.log 2>&1 &
    limit_procs
done
wait


# compute upper bounding coefficients for radiation
cat powheg.input-save | sed 's/parallelstage.*/parallelstage 3/' > powheg.input
(echo -n st3 ' ' ; date ) >> Timings.txt
for i in `seq $nprocesses`
do
    echo $i | $PROG > run-st3-$i.log 2>&1 &
    limit_procs
done
wait



# generate events 
cat powheg.input-save | sed 's/parallelstage.*/parallelstage 4/' > powheg.input
(echo -n st4 ' ' ; date ) >> Timings.txt
for i in `seq $nprocesses`
do
    echo $i | $PROG > run-st4-$i.log 2>&1 &
    limit_procs
done
wait

(echo -n end ' ' ; date ) >> Timings.txt




./runlh.sh
