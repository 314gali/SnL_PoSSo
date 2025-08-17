#### Script to compute graphs

import time 
import numpy
import matplotlib.pyplot as plt
import ast

################
#### Graphs ####
################

# For some reason, in some versions of Sage, the first computation of groebner basis by singular takes some time, we exclude it from mean computations
def mean_lines(M):
    res = []
    for i in M:
        res.append(numpy.mean(i[1:]))
    return(res)

def std_lines(M):
    res = []
    for i in M:
        res.append(numpy.std(i[1 :]))
    return res

def time_graph(L_x_1,L_x_2,L_y_1,L_y_2,name):

    plt.plot(L_x_1,numpy.log(L_y_1)/numpy.log(2))
    plt.plot(L_x_2,numpy.log(L_y_2)/numpy.log(2))

    plt.ylabel('GB Computation Time, log scale')
    plt.xlabel('Number of Variables')
    plt.legend(["Attack", "Random"], loc="upper left")

    plt.savefig(name)
    plt.clf()

    return()

def advantage_graph(L_x_1,L_x_2,L_y_1,L_y_2,name):

    n = max(len(L_x_1),len((L_x_2)))

    L_y_2 = numpy.array(L_y_2[:n-1])
    L_y_1 = numpy.array(L_y_1[:n-1])

    plt.plot(range(2,n+1),numpy.log(L_y_2[:n-1]/L_y_1[:n-1])/numpy.log(2))

    plt.ylabel('Advantage, log scale')
    plt.xlabel('Number of Variables')
    # plt.legend(["Attack", "Random"], loc="upper left")

    plt.savefig(name)
    plt.clf()

    return()

#################
##### Script ####
#################

n_var_max_atk = 11
n_var_max_random = 10
n_samples = 300

from pathlib import Path
from datetime import datetime

dir_name = f"benchmark-nsamples-{n_samples}"
Path(dir_name).mkdir(parents=True, exist_ok=True)
with open(f"{dir_name}/params.txt",'w') as f :
    f.write("Parameters :\n")
    f.write(f"n_var_max_atk={n_var_max_atk}\n")
    f.write(f"n_var_max_random={n_var_max_random}\n")
    f.write(f"n_samples={n_samples}")

TM_attack_lex = load("two_round_attack_lex_time_matrix.sobj")
TM_attack_degrevlex = load("two_round_attack_degrevlex_time_matrix.sobj")
TM_random_lex = load("two_round_random_lex_time_matrix.sobj")
TM_random_degrevlex = load("two_round_random_degrevlex_time_matrix.sobj")

mean_T_attack_lex = mean_lines(TM_attack_lex)
mean_T_attack_degrevlex = mean_lines(TM_attack_degrevlex)
mean_T_random_lex = mean_lines(TM_random_lex)
mean_T_random_degrevlex = mean_lines(TM_random_degrevlex)

time_graph(range(2 ,n_var_max_atk+1 ),range(2 ,n_var_max_random+1 ),mean_T_attack_lex,mean_T_random_lex,f'{dir_name}/two_rounds_lex.jpg')
time_graph(range(2 ,n_var_max_atk+1 ),range(2 ,n_var_max_random+1 ),mean_T_attack_degrevlex,mean_T_random_degrevlex,f'{dir_name}/two_rounds_degrevlex.jpg')
advantage_graph(range(2 ,n_var_max_atk+1 ),range(2 ,n_var_max_random+1 ),mean_T_attack_lex,mean_T_random_lex,f'{dir_name}/advantage_lex.jpg')
advantage_graph(range(2 ,n_var_max_atk+1 ),range(2 ,n_var_max_random+1 ),mean_T_attack_degrevlex,mean_T_random_degrevlex,f'{dir_name}/advantage_degrevlex.jpg')
