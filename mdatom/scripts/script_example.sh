#!/bin/bash
#
#------------------------------------------------------------
#
#            ********** SETUP *********
#
# Subdirectory in which to place the results of the task
# (if it already exists, it will be deleted and re-recreated)
DIR=task_2B
#
# Location of the mdatom executable(s)
PRGM_DIR=../build
#
# Initial configuration file
ICNF_FILE=../files/initial_2.xyz
#
# Parameter file template
PARA_FILE=../files/params_2B.tpl
#
# List of options to test
OPT_LIST="0.002 0.005 0.010 0.020"
#OPT_LIST="0.001 0.002 0.003 0.004 0.005 0.006 0.008 0.008 0.009 0.010 0.011 0.012 0.013 0.014 0.015 0.016 0.017 0.018 0.018 0.020"
#
#------------------------------------------------------------
#

rm -rf $DIR >& /dev/null
mkdir $DIR

cp $ICNF_FILE $DIR/initial.xyz
cp $PARA_FILE $DIR/params.tpl

for OPT in $OPT_LIST
do
  NUM_STEPS="$(echo "10/$OPT" | bc)"
  PARA_OPT=params_$OPT.inp
  sed "s/_NumberMDSteps_/$NUM_STEPS/g;s/_TimeStep_/$OPT/g" < $DIR/params.tpl > $DIR/$PARA_OPT
  OUTPUT_FILE=output_$OPT
  stdbuf -o0 $PRGM_DIR/mdatom $DIR/$PARA_OPT $DIR/initial.xyz | tee $DIR/$OUTPUT_FILE
  mv rdf.dat   $DIR/rdf_$OPT.dat
  mv final.xyz $DIR/final_$OPT.xyz
done

