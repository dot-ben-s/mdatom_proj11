.PHONY: all

all: default harmonic morse shake plot


default:
	mkdir data
	make -C ../build
	./../build/mdatom ../files/params_default.inp > data/out_1d
	mv final.xyz data/final_1d.xyz
	grep @PROP data/out_1d | awk '{print $$3,$$4,$$5,$$6}' > energies_1d.txt
	cp energies_1d.txt E_default.txt
	mv energies_1d.txt data
	mv rdf.dat data/rdf_default.dat
	mv traj.xyz data/traj_default.xyz

harmonic:
	./../build/mdatom ../files/params_harmonic.inp > data/out_1h
	mv final.xyz data/final_1h.xyz
	grep @PROP data/out_1h | awk '{print $$3,$$4,$$5,$$6}' > energies_1h.txt
	cp energies_1h.txt E_harmonic.txt
	mv energies_1h.txt data
	mv rdf.dat data/rdf_harmonic.dat
	mv traj.xyz data/traj_harmonic.xyz

morse:
	./../build/mdatom ../files/params_morse.inp > data/out_1m
	mv final.xyz data/final_1m.xyz
	grep @PROP data/out_1m | awk '{print $$3,$$4,$$5,$$6}' > energies_1m.txt
	cp energies_1m.txt E_morse.txt
	mv energies_1m.txt data
	mv rdf.dat data/rdf_morse.dat
	mv traj.xyz data/traj_morse.xyz
shake:
	./../build/mdatom ../files/params_shake.inp > data/out_1s
	mv final.xyz data/final_1s.xyz
	grep @PROP data/out_1s | awk '{print $$3,$$4,$$5,$$6}' > energies_1s.txt
	cp energies_1s.txt E_shake.txt
	mv energies_1s.txt data
	mv rdf.dat data/rdf_shake.dat
	mv traj.xyz data/traj_shake.xyz	

plot: plot_energies.py
	python3 plot_energies.py
	rm E_default.txt E_harmonic.txt E_morse.txt E_shake.txt
