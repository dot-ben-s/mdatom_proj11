.PHONY: all

all: default harmonic morse shake calculate

default:
	mkdir heat_capacity
	make -C ../build
	./../build/mdatom ../files/heat/params_default1.inp > heat_capacity/out_d1
	grep @PROP heat_capacity/out_d1 | awk '{print $$4}' > energy_d1.txt
	rm heat_capacity/out_d1

	./../build/mdatom ../files/heat/params_default2.inp > heat_capacity/out_d2
	grep @PROP heat_capacity/out_d2 | awk '{print $$4}' > energy_d2.txt
	rm heat_capacity/out_d2

harmonic:
	./../build/mdatom ../files/heat/params_harmonic1.inp > heat_capacity/out_h1
	grep @PROP heat_capacity/out_h1 | awk '{print $$4}' > energy_h1.txt
	rm heat_capacity/out_h1

	./../build/mdatom ../files/heat/params_harmonic2.inp > heat_capacity/out_h2
	grep @PROP heat_capacity/out_h2 | awk '{print $$4}' > energy_h2.txt
	rm heat_capacity/out_h2

morse:
	./../build/mdatom ../files/heat/params_morse1.inp > heat_capacity/out_m1
	grep @PROP heat_capacity/out_m1 | awk '{print $$4}' > energy_m1.txt
	rm heat_capacity/out_m1

	./../build/mdatom ../files/heat/params_morse2.inp > heat_capacity/out_m2
	grep @PROP heat_capacity/out_m2 | awk '{print $$4}' > energy_m2.txt
	rm heat_capacity/out_m2

shake:
	./../build/mdatom ../files/heat/params_shake1.inp > heat_capacity/out_s1
	grep @PROP heat_capacity/out_s1 | awk '{print $$4}' > energy_s1.txt
	rm heat_capacity/out_s1

	./../build/mdatom ../files/heat/params_shake2.inp > heat_capacity/out_s2
	grep @PROP heat_capacity/out_s2 | awk '{print $$4}' > energy_s2.txt
	rm heat_capacity/out_s2

calculate:
	python3 calulate_heat.py
	rm energy_*
	rm traj.xyz
	rm final.xyz
	rm rdf.dat
