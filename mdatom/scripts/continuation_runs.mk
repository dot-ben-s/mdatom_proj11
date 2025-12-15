.PHONY: all

all: default harmonic morse shake plot


default:
	mkdir data_cont
	make -C ../build
	./../build/mdatom ../files/continue_default.inp ./data/final_1d.xyz > data_cont/out_2d
	mv final.xyz data_cont/final_2d.xyz
	grep @PROP data_cont/out_2d | awk '{print $$3,$$4,$$5,$$6}' > energies_2d.txt
	grep @PROP data_cont/out_2d | awk '{print $$3,$$8}' > pressure_2d.txt
	cp energies_2d.txt E_default.txt
	cp pressure_2d.txt P_default.txt
	mv energies_2d.txt data_cont
	mv pressure_2d.txt data_cont
	mv rdf.dat data_cont/rdf_default.dat
	mv traj.xyz data_cont/traj_default.xyz

harmonic:
	./../build/mdatom ../files/continue_harmonic.inp ./data/final_1h.xyz > data_cont/out_2h
	mv final.xyz data_cont/final_2h.xyz
	grep @PROP data_cont/out_2h | awk '{print $$3,$$4,$$5,$$6}' > energies_2h.txt
	grep @PROP data_cont/out_2h | awk '{print $$3,$$8}' > pressure_2h.txt
	cp energies_2h.txt E_harmonic.txt
	cp pressure_2h.txt P_harmonic.txt
	mv energies_2h.txt data_cont
	mv pressure_2h.txt data_cont
	mv rdf.dat data_cont/rdf_harmonic.dat
	mv traj.xyz data_cont/traj_harmonic.xyz

morse:
	./../build/mdatom ../files/continue_morse.inp  ./data/final_1m.xyz > data_cont/out_2m
	mv final.xyz data_cont/final_2m.xyz
	grep @PROP data_cont/out_2m | awk '{print $$3,$$4,$$5,$$6}' > energies_2m.txt
	grep @PROP data_cont/out_2m | awk '{print $$3,$$8}' > pressure_2m.txt
	cp energies_2m.txt E_morse.txt
	cp pressure_2m.txt P_morse.txt
	mv energies_2m.txt data_cont
	mv pressure_2m.txt data_cont
	mv rdf.dat data_cont/rdf_morse.dat
	mv traj.xyz data_cont/traj_morse.xyz
shake:
	./../build/mdatom ../files/continue_shake.inp ./data/final_1s.xyz > data_cont/out_2s
	mv final.xyz data_cont/final_2s.xyz
	grep @PROP data_cont/out_2s | awk '{print $$3,$$4,$$5,$$6}' > energies_2s.txt
	grep @PROP data_cont/out_2s | awk '{print $$3,$$8}' > pressure_2s.txt
	cp energies_2s.txt E_shake.txt
	cp pressure_2s.txt P_shake.txt
	mv energies_2s.txt data_cont
	mv pressure_2s.txt data_cont	
	mv rdf.dat data_cont/rdf_shake.dat
	mv traj.xyz data_cont/traj_shake.xyz	

plot: plot_energies.py
	python3 plot_energies.py
	python3 plot_pressure.py
	python3 plot_rdf.py
	rm E_default.txt E_harmonic.txt E_morse.txt E_shake.txt
	rm P_*
