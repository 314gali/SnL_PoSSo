from monolith_package.implem_monolith import *

import time 
import numpy
from tqdm import tqdm
import matplotlib.pyplot as plt
import ast

###########################
#### System Generation ####
###########################

def n_d_terms(n,d):
    res = 0
    for i in range(d+1):
        res = res +binomial(n+i-1,n-1)
    return(res)

def gen_random_system(R,n_terms,deg,n_poly):
    poly_system = []
    for i in range(n_poly):
        poly_system.append(R.random_element(degree=deg,terms=n_terms))
    return(poly_system)


def two_round_attack_system_gen(p,Bars,M,n_branches,n_bars,n_rounds,E1,D1,E2,D2):

    assert len(D1) == n_branches
    assert len(E1) == n_branches
    assert len(D2) == n_branches
    assert len(E2) == n_branches

    # Monolith Instance
    monolith_instance = Monolith(p,Bars,M,n_branches,n_bars,n_rounds)
    F = GF(p)
    R = PolynomialRing(F,'x',n_branches)


    ## Round 1 

    # Input
    R1 = list(R.gens())
    R1_delta = [   R1[i] + E1[i] for i in range(n_branches)]
    #  x -> 2x Bars
    R1 = vector(R, [2*i for i in R1[:n_bars]]  + R1[n_bars:])
    R1_delta = vector(R, [2*i for i in R1_delta[:n_bars]]  + R1_delta[n_bars:])

    # Rest of the round function
    R1 = monolith_instance.weak_eval_round(R1,2)
    R1_delta = monolith_instance.weak_eval_round(R1_delta,2)

    # Set the differences to D
    R1_diff = [R1[i] - R1_delta[i] - D1[i] for i in range(n_branches)]

    ## Round 2

    # Input
    R2 = list(R1)
    R2_delta = [R1_delta[i] + E2[i] for i in range(n_branches)]

    #  x -> 2x Bars for the last n_bar, 0 for the firsts n_bar -1
    R2 = vector(R, [0 for i in R2[:n_bars-1]]+[2*R2[n_bars]]  + R2[n_bars:])
    R2_delta = vector(R, [0 for i in R2_delta[:n_bars-1]]+[2*R2_delta[n_bars]]  + R2_delta[n_bars:])

    # Bricks
    R2 = monolith_instance.bricks(R2)
    R2_delta = monolith_instance.bricks(R2_delta)

    # We set the differences to D2
    R2_diff = [R2[i] - R2_delta[i] - D2[i] for i in range(n_branches)]

    return(R1,R1_delta,R1_diff,R2,R2_delta,R2_diff)




###################
#### Benchmark ####
###################

def two_round_random_system_benchmark(p,n_min,n_max,n_samples,order):


    rand_time_matrix = []
    f_GB = open('two_round_random_GB.txt','w')
    F = GF(p)
    # For each number of variables 
    for i in range(n_min,n_max+1):
        R = PolynomialRing(F,'x',i,order=order)
        # For each sample
        temp_sys = []
        temp_GB = []
        temp_time = []
        n_terms_3 = n_d_terms(i,3)
        n_terms_1 = n_d_terms(i,1)
        n_branches = i
        # We keep the proportions of Monolith
        n_bars = int(i/3) +1

        for j in range(n_samples):

            # We generate i random polynomials in i variables
            rand_sys_3 = gen_random_system(R,n_terms_3,3,n_branches-n_bars)
            rand_sys_1 = gen_random_system(R,n_terms_1,1,n_bars)
            rand_sys = rand_sys_3 + rand_sys_1
            I_sys = R.ideal(rand_sys)
            
            t = time.time()

            ###########################################################
            ############### CHANGE FOR MAGMA HERE #####################
            ###########################################################

            # Computing Groebner Basis
            rand_GB = I_sys.groebner_basis('magma:GroebnerBasis')

            ###########################################################
            ###########################################################
            ###########################################################

            rand_time = time.time()-t
            # Appending values

            f_GB.write(str(list(rand_GB)))
            f_GB.write('\n')
            temp_time.append(rand_time)
            
        

        rand_time_matrix.append(temp_time)

    save(rand_time_matrix,f'two_round_random_{order}_time_matrix.sobj')

    return(rand_time_matrix)

# We put n_bars at 1/3 of branches, can change that to 1/2

def two_round_attack_system_benchmark(p,n_min,n_max,n_samples,order):

    two_round_sys_matrix = []
    two_round_GB_matrix = []
    two_round_time_matrix = []
    f_GB = open('two_round_attack_GB.txt','w')
    F = GF(p)
    # For each number of variables 
    for i in tqdm(range(n_min,n_max+1)):

        R = PolynomialRing(F,'x',i,order=order)
        # For each sample
        temp_sys = []
        temp_GB = []
        temp_time = []
        # Monolith instance parameters
        n_branches = i
        # We keep the proportions of Monolith
        n_bars = int(i/3) +1
        n_rounds = 6

        for j in tqdm(range(n_samples)):

            a = F.random_element()
            # Parameters
            M = matrix([[F.random_element() for k in range(n_branches)]for kk in range(n_branches)])
            E1 = [F.random_element() for j in range(n_branches)]
            D1 = [0]*(n_bars -1)+[a] +  [0]*(n_branches - n_bars)
            E2 = [0]*n_branches
            D2 =  [0]*(n_bars) + [F.random_element() for j in range(n_branches-n_bars)]

            # We generate round polynomials
            polys = two_round_attack_system_gen(p,None,M,n_branches,n_bars,n_rounds,E1,D1,E2,D2)
            

            # Attack System
            two_round_sys = list(polys[2])[:n_bars] + list(polys[5])[n_bars:]
            I_sys = R.ideal(two_round_sys)
            
            t = time.time()

            ###########################################################
            ############### CHANGE FOR MAGMA HERE #####################
            ###########################################################

            # Computing Groebner Basis
            #two_round_GB = I_sys.groebner_basis()
            two_round_GB = I_sys.groebner_basis('magma:GroebnerBasis')

            ###########################################################
            ###########################################################
            ###########################################################

            two_round_time = time.time()-t
            # Appending values
            f_GB.write(str(list(two_round_GB)))
            f_GB.write('\n')
            temp_time.append(two_round_time)

        two_round_time_matrix.append(temp_time)


    save(two_round_time_matrix,f'two_round_attack_{order}_time_matrix.sobj')

    return(two_round_time_matrix)



#################
##### Script ####
#################

n_var_max_atk = 11
n_var_max_random = 10
n_samples = 300
print("----- Début du calcul pour le vrai système -----")
TM_attack = two_round_attack_system_benchmark(p_goldilocks,2,n_var_max_atk,n_samples)
print("----- Fin du calcul pour le vrai système -----")
print('#'*25)
print('')
print("----- Début du calcul pour le système random -----")
TM_random = two_round_random_system_benchmark(p_goldilocks,2,n_var_max_random,n_samples)
print("----- Fin du calcul pour le système random -----")
print("#"*25)



################
#### Graphs ####
################

# Use file script.sage to generate graphs