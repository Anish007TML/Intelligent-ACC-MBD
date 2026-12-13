CC      = gcc
CFLAGS  = -O2 -std=c99 -Wall -Wextra -pedantic

acc_sil: acc_controller.c main.c acc_controller.h
	$(CC) $(CFLAGS) -o acc_sil acc_controller.c main.c -lm

test: acc_sil
	./acc_sil MPC ../results/test_vectors_mpc.csv ../results/c_output_mpc.csv
	./acc_sil PID ../results/test_vectors_pid.csv ../results/c_output_pid.csv

clean:
	rm -f acc_sil acc_sil.exe
