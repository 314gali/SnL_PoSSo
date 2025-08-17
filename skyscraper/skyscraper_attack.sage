
from collections import defaultdict

p_BLS381 = 0x73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001

Fp = GF(p_BLS381)


def circular_shift(x, k, n):
    """
    Shift circularly the bits of an n-bit word of k positions towards the most significant bit.
    """
    return ((x  << k) | (x >> (n-k))) & (2**n-1)

def bitwise_not(x, n):
    """
    Compute the bitwise not of an n-bit word.
    """
    return x ^^ (2**n -1)

def chi8(x):
    """
    Compute the 8-bit Daemen chi function.
    """
    return x ^^ (circular_shift(bitwise_not(x, 8), 1, 8) & circular_shift(x, 2, 8) & circular_shift(x, 3, 8))

def L(x):
    """
    Compute the lookups in the SkyScraper hash function.
    """
    return circular_shift(chi8(x), 1, 8)


def Bar(x):
    """
    The Bar function defined in the article.
    """
    x_int = ZZ(x)
    
    x_list = []
    
    for i in range(32):
        x_list.append(x_int % 256)
        x_int //= 256
    y_list = [L(xi) for xi in x_list]
    y_list = y_list[16:] + y_list[:16]
    
    y = Fp(0)
    for i in range(32):
        y += 2**(8*i)*y_list[i]
    return y

def Rot(x):
    """
    The Bar function defined in the article.
    """
    x_int = ZZ(x)
    
    x_list = []
    
    for i in range(32):
        x_list.append(x_int % 256)
        x_int //= 256
    y_list = x_list[16:] + x_list[:16]
    
    y = Fp(0)
    for i in range(32):
        y += 2**(8*i)*y_list[i]
    return y


def SkyScraper(xL, xR, rcons):
    """
    The full SkyScraper permutation.
    """
    yL, yR = xL, xR
    
    for i in range(2):
        yL, yR = yR + yL**2 + rcons[i], yL
    for i in range(2):
        yL, yR = yR + Bar(yL) + rcons[i+2], yL
    for i in range(2):
        yL, yR = yR + yL**2 + rcons[i+4], yL
    for i in range(2):
        yL, yR = yR + Bar(yL) + rcons[i+6], yL
    for i in range(2):
        yL, yR = yR + yL**2 + rcons[i+8], yL
    return yL, yR

def inbound_phase(delta_in_L, delta_in_R, delta_out_L, delta_out_R):
    """
    Find values in the middle to get the differential you need in input and output.
    """
    delta_R = delta_in_L
    delta_L = delta_out_R
    
    x_L =  (delta_out_L  - delta_L**2 - delta_R)    / (2*delta_L)
    x_R =  (delta_L      - delta_R**2 - delta_in_R) / (2*delta_R)
    
    return (x_L, x_R, delta_L, delta_R)

def select_delta_out(delta):
    """
    Select a delta_out which will propagate with high probability in outbound phase.
    """
    delta_out_L = Rot(delta[1])
    delta_out_R = - (delta[0]+delta[2])
        
    return delta_out_L, delta_out_R

def select_delta_in(delta):
    """
    Select a delta_in which will propagate with high probability in outbound phase.
    """
    delta_in_L = delta[0]+delta[2]
    delta_in_R = Rot(delta[1])
    
    return delta_in_L, delta_in_R

def get_input_pair(delta_in, delta_out, rcons):
    """
    Given delta_in, delta_out, compute the input pair.
    """
    delta_in_L, delta_in_R = select_delta_in(delta_in)
    delta_out_L, delta_out_R = select_delta_out(delta_out)
    (x_L, x_R, delta_L, delta_R) = inbound_phase(delta_in_L, delta_in_R, delta_out_L, delta_out_R)
    
    x_L1 = x_L
    x_L2 = x_L + delta_L
    x_R1 = x_R
    x_R2 = x_R + delta_R
    
    x_L1, x_R1 = x_R1, x_L1
    x_L2, x_R2 = x_R2, x_L2

    x_L1, x_R1 = x_R1 - (x_L1**2 + rcons[4]), x_L1
    x_L2, x_R2 = x_R2 - (x_L2**2 + rcons[4]), x_L2
    
    for i in range(2):
        x_L1, x_R1 = x_R1 - (Bar(x_L1) + rcons[3-i]), x_L1
        x_L2, x_R2 = x_R2 - (Bar(x_L2) + rcons[3-i]), x_L2
    
    for i in range(2):
        x_L1, x_R1 = x_R1 - (x_L1**2 + rcons[1-i]), x_L1
        x_L2, x_R2 = x_R2 - (x_L2**2 + rcons[1-i]), x_L2
    
    x_L1, x_R1 = x_R1, x_L1
    x_L2, x_R2 = x_R2, x_L2

    return [[x_L1, x_R1], [x_L2, x_R2]]


def gen_good_small_delta(success_proba):
    """
    Generate the small S-box-level good differentials for the collision attack on compression function.
    """
    dic_diff = defaultdict(int)
    dic_trail = defaultdict(int)

    small_delta = []

    for x in range(256):
        for a in range(x+1, 256):
            b = L(a) - L(x)

            dic_diff[(a-x, b)] += 1


    for (a, b) in dic_diff.keys():
        for (c, d) in dic_diff.keys():
            if c == b:
                dic_trail[(a, b, d)] = dic_diff[(a, b)]*dic_diff[(c, d)]
            if c == -b:
                dic_trail[(a, b, -d)] = dic_diff[(a, b)]*dic_diff[(c, d)]

    dic_trail = dict(sorted(dic_trail.items(), key=lambda item: -item[1]))
    
    failure_proba = 1
    complexity = 0

    for delta in dic_trail.keys():
        complexity += 32
        failure_proba *= (1- (dic_trail[delta]/2**16)**2)**32

        small_delta.append(list(delta))

        if failure_proba < 1-success_proba:
            break

    return small_delta, complexity


def gen_good_delta(small_delta):
    """
    Generate the deltas giving a high differential probability.
    """
    good_delta = []

    for delta in small_delta:
        for i in range(32):
            good_delta.append([Fp(delta_k*2**(8*i)) for delta_k in delta])
    return good_delta


def trunc_diff(rcons, good_delta):
    """
    Find input-output pairs mathing some truncated differential characteristic.
    """
    for delta_in in good_delta:
        for delta_out in good_delta:
            [[x_L1, x_R1], [x_L2, x_R2]] = get_input_pair(delta_in, delta_out, rcons)
            y_L1, y_R1 = SkyScraper(x_L1, x_R1, rcons)
            y_L2, y_R2 = SkyScraper(x_L2, x_R2, rcons)

            if (x_L2 - x_L1 == delta_in[0]) and (y_R2 - y_R1 == -1*delta_out[0]):
                print("Input 1 is:")
                print(hex(x_L1), hex(x_R1))
                print("Input 2 is:")
                print(hex(x_L2), hex(x_R2))
                print("Output 1 is:")
                print(hex(y_L1), hex(y_R1))
                print("Output 2 is:")
                print(hex(y_L2), hex(y_R2))
                print("Differential: ({}, ?) -> (?, {})".format(hex(x_L2 - x_L1), hex(y_R2 - y_R1)))


def collision_9(rcons, good_delta):
    """
    Find input-output pairs mathing some truncated differential characteristic.
    """
    for delta in good_delta:
        # Avoid a division by 0 in the inbound phase.
        if delta[0] + delta[2]==0:
            continue

        [[x_L1, x_R1], [x_L2, x_R2]] = get_input_pair(delta, delta, rcons)
        y_L1, y_R1 = SkyScraper(x_L1, x_R1, rcons)
        y_L2, y_R2 = SkyScraper(x_L2, x_R2, rcons)

        if (x_L2 - x_L1 + y_R2 - y_R1 == 0):
            # return 1 if a collision was found for this choice of constants
            return 1
    return 0


def test_trunc_diff():
    # Use the deltas that have the highest probability differentials.
    small_delta = [[1, 2, 4], [2, 4, 8], [4, 8, 16], [8, 16, 32], [16, 32, 64]]
    good_delta = gen_good_delta(small_delta)

    # Use round constans from the reference implementation
    rcons = [0, 17829420340877239108687448009732280677191990375576158938221412342251481978692, 
         27740342931201890067831390843279536630457710544396725670188095857896839417202, 17048088173265532689680903955395019356591870902241717143279822196003888806966, 
         4641041932484616674503150018277105937647322787229235415313079154504538247098, 23518768991468467328187394347260979305359711922005254253047385842741274989784, 
         42924498470449697215909973597747708755064028547754583139137172884417685452938, 4670171540012394890944659920922397025152994631853985835833059662854559397332, 
         16971509144034029782226530622087626979814683266929655790026304723118124142299, 0]

    print("Finding truncated differentials for one instance:")
    trunc_diff(rcons, good_delta)

def test_collision_9(success_proba, n_iterations):
    score = 0

    print("Looking for good 2-round differential trails:")

    # This is a precomputation step depending only on the S-boxes.
    small_delta, complexity = gen_good_small_delta(success_proba)
    good_delta = gen_good_delta(small_delta)

    print("Success probability: {}, time complexity: 2^{}.".format(success_proba, float(log(complexity, 2))))


    print("Looking for collisions on the 9-round compression:")

    for k in range(n_iterations):
        rcons = [Fp.random_element() for i in range(10)]
        score += collision_9(rcons, good_delta)

    proba = float(score / n_iterations)

    print("A collision was found with probability {} over the choice of constants.".format(proba))
    print("Over {} instances of SkyScraper.".format(n_iterations))



if __name__ == "__main__":
    test_trunc_diff()

    success_proba = 0.9
    n_iterations = 20

    test_collision_9(success_proba, n_iterations)

