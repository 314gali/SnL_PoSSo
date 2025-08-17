
p = 2**64 - 2**32 + 1
Fp = GF(p)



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

def bar(x):
    """
    Compute the lookups in the Monolith hash function.
    """
    return circular_shift(chi8(x), 1, 8)


def decompose(x):
    """
    Decompose a field element into an array of bytes.
    """
    x_int = int(x)
    x_list = []

    for i in range(8):
        x_list.append(x_int % 256)
        x_int //= 256
    return x_list

def compose(x_list):
    """
    Recompose an array of bytes into a field element.
    """
    x_int = 0

    for i in range(8):
        x_int += x_list[i]*2**(8*i)
    
    x = Fp(x_int)
    return x


def bars(x):
    """
    Apply the bars S-box.
    """
    x_list = decompose(x)
    y_list = [bar(xi) for xi in x_list]
    y = compose(y_list)
    return y


## Define the matrix and round constants for the 8-branch version.

Mrow_8 =  vector(Fp, [
    23, 8, 13, 10, 7, 6, 21, 8
])
M_8 = matrix.circulant(Mrow_8).transpose()


rcons_8 = [[16247657010527959352, 3507341496370419234, 12986194972226691144, 13243872069887723420, 
            16468357641549368339, 6269510718399009150, 6783020747541032855, 8294350332713351371], 
            [9320936503255354367, 14251412441843052930, 17491509512888830897, 12736700943799519351, 
            11596096110565786530, 16867432666032818301, 14621838757525000458, 5309238115328529065], 
            [6848259424028922199, 11536213859200672197, 12649922143116771506, 5439448048615575904, 
            16291170983163463236, 16341549610642192450, 16349921770106162732, 14943262463155389851], 
            [14446932734031609072, 3735712625733861496, 1930858825874578566, 16340179516748881854, 
            1920381666062862052, 17844728832468394559, 17263012147613388504, 14537818064995220684], 
            [15443225644728171840, 1533890869557709600, 11223567746539997113, 10849671395254288924, 
            3257282833733138049, 11139291983387289124, 16580220587904809662, 1722121024065536437], 
            [0, 0, 0, 0, 0, 0, 0, 0]]
rcons_8 = [vector(Fp, rci) for rci in rcons_8]


def Monolith_8_2R(x):
    """
    A two-round version of the 8-branch compression function.
    """
    y = M_8 * x

    for r in range(2):
        for i in range(4):
            y[i] = bars(y[i])
        
        for i in range(1, 8):
            y[i] += y[i-1]**2
        
        y = M_8 * y + rcons_8[r]

    return y[:4] + x[:4]
    



## Define the matrix and round constants for the 12-branch version.

Mrow_12 =  vector(Fp, [
    7, 23, 8, 26, 13, 10, 9, 7, 6, 22, 21, 8
])
M_12 = matrix.circulant(Mrow_12).transpose()


rcons_12 = [[13596126580325903823, 5676126986831820406, 11349149288412960427, 3368797843020733411, 16240671731749717664, 9273190757374900239, 
            14446552112110239438, 4033077683985131644, 4291229347329361293, 13231607645683636062, 1383651072186713277, 8898815177417587567], 
            [2383619671172821638, 6065528368924797662, 16737578966352303081, 2661700069680749654, 7414030722730336790, 18124970299993404776, 
            9169923000283400738, 15832813151034110977, 16245117847613094506, 11056181639108379773, 10546400734398052938, 8443860941261719174], 
            [15799082741422909885, 13421235861052008152, 15448208253823605561, 2540286744040770964, 2895626806801935918, 8644593510196221619, 
            17722491003064835823, 5166255496419771636, 1015740739405252346, 4400043467547597488, 5176473243271652644, 4517904634837939508], 
            [18341030605319882173, 13366339881666916534, 6291492342503367536, 10004214885638819819, 4748655089269860551, 1520762444865670308, 
            8393589389936386108, 11025183333304586284, 5993305003203422738, 458912836931247573, 5947003897778655410, 17184667486285295106], 
            [15710528677110011358, 8929476121507374707, 2351989866172789037, 11264145846854799752, 14924075362538455764, 10107004551857451916, 
            18325221206052792232, 16751515052585522105, 15305034267720085905, 15639149412312342017, 14624541102106656564, 3542311898554959098], 
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
rcons_12 = [vector(Fp, rci) for rci in rcons_12]


def Monolith_12_2R(x):
    """
    A two-round version of the 12-branch sponge function.
    """
    y = vector(Fp, list(x) + [0 for i in range(4)])
    y = M_12 * y

    for r in range(2):
        for i in range(4):
            y[i] = bars(y[i])
        
        for i in range(1, 12):
            y[i] += y[i-1]**2
        
        y = M_12 * y + rcons_12[r]

    return y[:4]


## Experience on the 8-branch compression.

K8.<x1, x2, x3, x4, y1, y2, y3> = PolynomialRing(Fp, 7, order="degrevlex")

M_8K = matrix(K8, M_8)
M_8K_inv = matrix(K8, M_8.inverse())



def Monolith_8_gen_system(bars_input_values):
    """
    Generate the system for the 8-branch compression function.
    """
    equations = []

    x = bars_input_values + [x1, x2, x3, x4]
    x_in = M_8K_inv*vector(K8, x)


    bars_output_values = [bars(c) for c in bars_input_values]
    y = bars_output_values + [x1, x2, x3, x4]

    for i in range(7, 0, -1):
        y[i] = y[i] + y[i-1]**2

    equations.append(y1 - y[-1])
    equations.append(y2 - y[-2])
    equations.append(y3 - y[-3])

    y[-1] = y1
    y[-2] = y2
    y[-3] = y3

    y = M_8K*vector(K8, y) + rcons_8[0]

    for i in range(4):
        y[i] *= 2


    for i in range(7, 0, -1):
        y[i] = y[i] + y[i-1]**2


    y = M_8K*vector(K8, y) + rcons_8[1]

    equations = equations + list(y[:4] + x_in[:4])
    return equations





equations = Monolith_8_gen_system([Fp.random_element() for i in range(4)])
I = ideal(K8, equations)


print("Equations for the preimage attack on 8-branch compression:")
print(equations)


from time import time

t = time()

G = I.groebner_basis(algorithm='magma:GroebnerBasis')
print("Solving degree equals: {}.".format(max([g.degree() for g in G])))




K8 = K8.change_ring(order="lex")
I = ideal(K8, equations)

G_lex = I.groebner_basis(algorithm='magma:GroebnerBasis')

print("Ideal degree equals: {}.".format(G_lex[-1].degree()))

print("Time taken: {}".format(time()-t))




## Experience on the 12-branch sponge.

K12.<z1, z2, z3, z4> = PolynomialRing(Fp, 4, order="degrevlex")

M_12K = matrix(K12, M_12)


def Monolith_12_gen_system(bars_input_values):
    """
    Generate the system for the 12-branch sponge function.
    """
    M_12_inv_sub = M_12.inverse()[8:, 4:]

    basis = matrix(K12, M_12_inv_sub.right_kernel().basis()).transpose()

    z = basis*vector(K12, [z1, z2, z3, z4])
    z = vector(K12, [0 for i in range(4)] + list(z))

    bars_input_values = M_12*vector(Fp, bars_input_values + [0 for i in range(8)])
    
    for i in range(4):
        bars_input_values[i] = bars(bars_input_values[i])

    bars_output_values = vector(K12, bars_input_values)

    z = z + bars_output_values


    for i in range(11, 0, -1):
        z[i] = z[i] + z[i-1]**2

    z = M_12K*vector(K12, z) + rcons_12[0]

    for i in range(4):
        z[i] *= 2


    for i in range(11, 0, -1):
        z[i] = z[i] + z[i-1]**2

    z = M_12K*vector(K12, z) + rcons_12[1]

    equations = list(z[:4])
    return equations



equations = Monolith_12_gen_system([Fp.random_element() for i in range(4)])
I = ideal(K12, equations)


print("\nEquations for the preimage attack on 12-branch sponge:")
print(equations)


from time import time

t = time()

G = I.groebner_basis(algorithm='magma:GroebnerBasis')
print("Solving degree equals: {}.".format(max([g.degree() for g in G])))


K12 = K12.change_ring(order="lex")
I = ideal(K12, equations)

G_lex = I.groebner_basis(algorithm='magma:GroebnerBasis')

print("Ideal degree equals: {}.".format(G_lex[-1].degree()))

print("Time taken: {}".format(time()-t))


