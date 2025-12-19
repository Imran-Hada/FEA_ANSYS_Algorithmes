import numpy as np
import Elements

def SELEMP1(vdle, matCoord, vecMate, matSige) ->None:
    ## ==================================================== ##
     #Calcul des contraintes aux noeuds
     # El�ment poutre formulation mince
    ## -----------------------------------------------------------------------
    hf = E = A = Ig = Le = dx = dy = b = h = float()

    E = vecMate[0] # module d'Young
    b = vecMate[1] # largeur de la poutre
    h = vecMate[2] #hauteur de la poutre

    A = b * h
    Ig = (b * h * h * h) / 12
    hf = E * Ig

    dx = matCoord[1][0] - matCoord[0][0]
    dy = matCoord[1][1] - matCoord[0][1]
    Le = ((dx * dx) + (dy * dy))**0.5 #Longueur de la poutre

    cos = dx / Le
    sin = dy / Le

    matD = np.zeros((6, 6)) # matrice de rigidité locale

    ## -- matrice de rigidé de membrane -- ##
    matD[0][0] = matD[3][3] = E * A / Le
    matD[0][3] = matD[3][0] = -E * A / Le

    ## -- Matrice de Flexion -- ##
    matD[1][1] = matD[4][4] = 12 * hf / ((Le)**3)
    matD[1][2] = matD[2][1] = matD[1][5] = matD[5][1] = 6*hf / ((Le)**2)
    matD[2][2] = matD[5][5] = 4 * hf/Le

    matD[1][4] = matD[4][1] = -12 * hf / ((Le)**3)
    matD[2][4] = matD[4][2] = matD[4][5] = matD[5][4] = -6 * hf / ((Le)**2)
    matD[2][5] = matD[5][2] = 2 * hf / Le

    ## --- Matrice d'orientation --- ##
    matT = np.zeros((6,6))

    matT[0][0] = matT[1][1] = matT[3][3] = matT[4][4] = cos
    matT[0][1] = matT[3][4] = -sin
    matT[1][0] = matT[4][3] = sin
    matT[2][2] = matT[5][5] = 1

    # ==== déformations et contraintes ==== #
    # Calcul du vecteur de force aux noeuds
    force_node = np.zeros((6))
    force_node = -1 * (matD @ (matT @ vdle))

    # Contrainte normal #
    matSige[0][0] = force_node[0] / A
    matSige[0][1] = force_node[3] / A

    # Contrainte Cisaillement (tranchant) #
    matSige[1][0] = force_node[1] * 1.5 / (b * h)
    matSige[1][1] = force_node[4] * 1.5 / (b * h)

    # contrainte flechissant #
    matSige[2][0] = force_node[2] * (h/2) / Ig
    matSige[2][1] = force_node[5] * (h/2) / Ig

def SelemT3(vdle, matCoord, vecMate, matSige) -> None:
#=======================================================================
#     calcul de la matrice de rigidit� �l�mentaire
#     El�ment T3
#-----------------------------------------------------------------------
    # Récupération des propriétés matériaux
    E = vecMate[0] # Module d'Young
    nu = vecMate[1] # Coefficient de poisson
    epaisseur = vecMate[2] # epaisseur
    
    # Récupération des points coordonnées
    x1 = matCoord[0][0]
    y1 = matCoord[0][1]
    x2 = matCoord[1][0]
    y2 = matCoord[1][1]
    x3 = matCoord[2][0]
    y3 = matCoord[2][1] 
    # Calcul des coefficients
    b1 = y2-y3
    b2 = y3-y1
    b3 = y1-y2
    c1 = x3-x2
    c2 = x1-x3
    c3 = x2-x1
    a1 = (x2*y3) - (x3*y2)
    a2 = (x3*y1) - (x1*y3)
    a3 = (x1*y2) - (x2*y1)
    # Calcul de l'aire A : formule pour calculer l'air d'un triangle A= 1/2 ⋅(x2​y3​−x3​y2​+x3​y1​−x1​y3​+x1​y2​−x2​y1​)
    A = 0.5 * (a1 + a2 + a3)  # cette formule vaut enfaite 0.5 * detJ                                                                                                                        
        # exceptions
    if A == 0:
        raise ValueError("Aire nulle : triangle dégénéré.")

    # ---------  Matrices B, D et Vecteur Vsigma -----------------#
    matB = np.zeros((3,6))
    matD = np.zeros((3,3))
    Vsigma = np.zeros((3)) #vecteur de contraintes

    # matrice [B]
    matB[0][0] = matB[2][1] = b1 / (2 * A)
    matB[2][0] = matB[1][1] = c1 / (2 * A)

    matB[0][2] = matB[2][3] = b2 / (2 * A)
    matB[2][2] = matB[1][3] = c2 / (2 * A)
	
    matB[0][4] = matB[2][5] = b3 / (2 * A)
    matB[2][4] = matB[1][5] = c3 / (2 * A)

    # matrice [D]
    a = 0 # Si a = 0 contrainte plane si a = 1 déformation planes
    matD[0][0] = matD[1][1] = E*((1 - a) * nu) / ((1 + nu) * (1 - nu - a * nu))
    matD[0][1] = matD[1][0] = (E * ((1 - a)* nu)/((1 + nu) * (1 - nu - a * nu))) * (nu / ((1 - a) * nu))
    matD[2][2] = (E * (1 - a * nu) /((1 + nu) * (1-nu-a*nu))) * ((1-nu-a*nu) / (2 * (1-a*nu)))
    
    # override D with correct plane-stress form before computing stresses
    fac = float(E / (1.0 - nu*nu))
    matD[0][0] = fac
    matD[0][1] = fac * nu
    matD[1][0] = fac * nu
    matD[1][1] = fac
    matD[2][2] = fac * (1.0 - nu) / 2.0

    Vsigma = matD @ (matB @ vdle)

    matSige[0][0] = matSige[0][1] = matSige[0][2] = Vsigma[0]
    matSige[1][0] = matSige[1][1] = matSige[1][2] = Vsigma[1]
    matSige[2][0] = matSige[2][1] = matSige[2][2] = Vsigma[2]
    # Von Mises (contrainte plane) et contraintes principales
    sx, sy, txy = Vsigma[0], Vsigma[1], Vsigma[2]
    mises = ((sx*sx - sx*sy + sy*sy + 3.0*txy*txy))**0.5
    rad = ((sx - sy)**2 + (2.0 * txy)**2)**0.5
    s1 = 0.5 * (sx + sy + rad)
    s2 = 0.5 * (sx + sy - rad)
    matSige[3][0] = matSige[3][1] = matSige[3][2] = mises
    matSige[4][0] = matSige[4][1] = matSige[4][2] = s1
    matSige[5][0] = matSige[5][1] = matSige[5][2] = s2

    # Energie de déformation élémentaire: Ed = 1/2 * u^T * K_e * u (K_e = |A|*t*B^T D B)
    ke_loc = (abs(A) * epaisseur) * (matB.T @ (matD @ matB))
    udotKu = float(np.array(vdle).T @ (ke_loc @ np.array(vdle)))
    Ed = 0.5 * udotKu
    matSige[6][0] = matSige[6][1] = matSige[6][2] = Ed

def SelemT3_axi(vdle, matCoord, vecMate, matSige):
    # Matrice B & D
    # récupération des coordonnées
    x1 = matCoord[0][0]
    y1 = matCoord[0][1]
    x2 = matCoord[1][0]
    y2 = matCoord[1][1]
    x3 = matCoord[2][0]
    y3 = matCoord[2][1]
    #Calcul des coefficients
    b1 = y2-y3
    b2 = y3-y1
    b3 = y1-y2
    c1 = x3-x2
    c2 = x1-x3
    c3 = x2-x1
    a1 = (x2*y3) - (x3*y2)
    a2 = (x3*y1) - (x1*y3)
    a3 = (x1*y2) - (x2*y1)
    # Calcul de l'air
    A = 0.5 * (a1 + a2 + a3)
    r1 = matCoord[0][0]
    r2 = matCoord[1][0]
    r3 = matCoord[2][0]
    z1 = matCoord[0][1]
    z2 = matCoord[1][1]
    z3 = matCoord[2][1]
    # Calcul de r et z moyen
    rmoy = (r1+r2+r3)/3
    zmoy = (z1+z2+z3)/3
    # exceptions
    if A == 0:
        raise ValueError("Aire nulle : triangle dégénéré.")
    if rmoy == 0:
            raise ValueError("rmoy = 0 : division par zéro.")
        #Calcul de Ni
    N1 = float((a1 + (b1 * rmoy) + (c1 * zmoy)) / (2 * A))
    N2 = float((a2 + (b2 * rmoy) + (c2 * zmoy)) / (2 * A))
    N3 = float((a3 + (b3 * rmoy) + (c3 * zmoy)) / (2 * A))
    # Calcul de la matrice B en dérivant Ni
    matB = np.zeros((4,6))
    
    matB[0][0] = matB[3][1] = b1 / (2*A)
    matB[1][0] = N1 / rmoy
    matB[3][0] = matB[2][1] = c1 / (2*A)
    
    matB[0][2] = matB[3][3] = b2 / (2*A)
    matB[1][2] = N2 / rmoy
    matB[3][2] = matB[3][2] = c2 / (2*A)
    
    matB[0][4] = matB[3][5] = b3 / (2*A)
    matB[1][4] = N3 / rmoy
    matB[3][4] = matB[2][5] = c3 / (2*A)
    
    matD = np.zeros((4,4))
    E = float(vecMate[0])
    nu = float(vecMate[1])
    pi = np.pi
    matD[0][0] = matD[1][1] = matD[2][2] = (E * (1 - nu)) / ((1 + nu)*(1 - 2 * nu))
    matD[0][1] = matD[0][2] = matD[1][0] = matD[1][2] = matD[2][0] = matD[2][1] = (E * nu)/((1 + nu)*(1 - 2 * nu))
    matD[3][3] = (E * (1 - (2 * nu))) / (2 * (1 + nu) * (1 - 2 * nu))
    # Calcul de la deformation
    epsilon = np.zeros((4))
    sigma  = np.zeros((4)) 
    # epsilon = B * U // sigma = D * Epsilon
    epsilon = matB @ vdle
    sigma = matD @ epsilon
    #Stress
    Srr = sigma[0]
    Stt = sigma[1]
    Szz = sigma[2]
    Srz = sigma[3]
    # Mises Stress
    Mises = np.sqrt(0.5*((Srr-Szz)*(Srr-Szz) + (Szz*Szz) + (Srr*Srr) + (6*Srz*Srz)))
    matSige[0][0] = matSige[0][1] = matSige[0][2] = Srr
    matSige[1][0] = matSige[1][1] = matSige[1][2] = Stt
    matSige[2][0] = matSige[2][1] = matSige[2][2] = Szz
    matSige[3][0] = matSige[3][1] = matSige[3][2] = Srz
    matSige[4][0] = matSige[4][1] = matSige[4][2] = Mises
    #matSige.print();

def SelemQ4_axi(vdle, matCoord, vecMate, matSige) -> None:
    #------ Constantes et variables ------- #
    # - scalaires - #
    gauss_point = 4
    sign = -1
    E = float(vecMate[0])
    nu = float(vecMate[1])
    pi = np.pi
    r = float() # rayon
    s = t = float() # variables pour remplir la matrice ke
    detJ = float()
    Srr = Szz = Stt = Srz = Mises = 0
    # - Vecteurs - #
    ksi = np.zeros((gauss_point))
    etain = np.zeros((gauss_point))
    N = np.zeros((gauss_point))
    epsilon = np.zeros((4))
    sigma = np.zeros((4))
    # - Matrices - #
    J = np.zeros((2,2))
    Jinv = np.zeros((2,2))
    dN = np.zeros((2,4))
    dNF = np.zeros((2,4))
    matD = np.zeros((4,4))
    matB = np.zeros((4,8))

    ### ================== CALCUL de KSI et ETAIN ===================== ###
    #ksi
    for i in range(len(ksi)):
        ksi[i] = ((1./3)**0.5) * sign
        sign = sign * (-1)
    #etain
    etain[0] = -((1./3)**0.5)
    etain[1] = -((1./3)**0.5)
    etain[2] = ((1./3)**0.5)
    etain[3] = ((1./3)**0.5)

    ###=========================== MATRICE D ============================== ### 

    # - matrice - #
    matD[0][0] = matD[1][1] = matD[2][2] = (E * (1 - nu)) / ((1 + nu) * (1 - (2 * nu)))
    matD[0][1] = matD[0][2] = matD[1][0] = matD[1][2] = matD[2][0] = matD[2][1] = (E * nu) / ((1 + nu) * (1 - (2 *nu)))
    matD[3][3] = (E * (1 - (2*nu)))/(2 * (1 + nu) * (1 - (2*nu)))

    # - initialisation de la matrice Ke - #
    ke = np.zeros((6,6))

    # - Remplissage de la matrice ke - #

    for i in range(4):
        s = ksi[i]
        t = etain[i]
        # - fonctions de forme - #
        N[0] = (1./4) * (1 - s) * (1 - t)
        N[1] = (1./4) * (1 + s) * (1 - t)
        N[2] = (1./4) * (1 + s) * (1 + t)
        N[3] = (1./4) * (1 - s) * (1 + t)
        r = (N[0] * matCoord[0][0]) + (N[1] * matCoord[1][0]) + (N[2] * matCoord[2][0]) + (N[3] * matCoord[3][0])

        # - dérivés - #
        dN[0][0] = (-1./4) * (1 - t)
        dN[0][1] = (1./4) * (1 - t)
        dN[0][2] = (1./4) * (1 + t)
        dN[0][3] = (-1./4) * (1 + t)

        dN[1][0] = (-1./4) * (1 - s)
        dN[1][1] = (-1./4) * (1 + s)
        dN[1][2] = (1./4) * (1 + s)
        dN[1][3] = (1./4) * (1 - s)

        J = np.dot(dN,matCoord)
        detJ = np.linalg.det(J)
        Jinv = np.linalg.inv(J)
        dNF = np.dot(Jinv, dN)

        ##======== MATRICE B ===============##
        matB[0][0] = dNF[0][0]
        matB[0][2] = dNF[0][1]
        matB[0][4] = dNF[0][2]
        matB[0][6] = dNF[0][3]

        matB[1][0] = N[0] / r
        matB[1][2] = N[1] / r
        matB[1][4] = N[2] / r
        matB[1][6] = N[3] / r

        matB[2][1] = dNF[1][0]
        matB[2][3] = dNF[1][1]
        matB[2][5] = dNF[1][2]
        matB[2][7] = dNF[1][3]
        
        matB[3][0] = dNF[1][0]
        matB[3][1] = dNF[0][0]
        matB[3][2] = dNF[1][1]
        matB[3][3] = dNF[0][1]
        matB[3][4] = dNF[1][2]
        matB[3][5] = dNF[0][2]
        matB[3][6] = dNF[1][3]
        matB[3][7] = dNF[0][3]

        # ==== déformations et contraintes ==== #
        epsilon = matB @ vdle
        sigma = matD @ epsilon
        Srr, Stt, Szz, Srz = sigma
        Mises = np.sqrt(0.5*((Srr-Szz)*(Srr-Szz) + (Szz*Szz) + (Srr*Srr) + (6*Srz*Srz)))
        matSige[0][0] = matSige[0][1] = matSige[0][2] = Srr
        matSige[1][0] = matSige[1][1] = matSige[1][2] = Stt
        matSige[2][0] = matSige[2][1] = matSige[2][2] = Szz
        matSige[3][0] = matSige[3][1] = matSige[3][2] = Srz
        matSige[4][0] = matSige[4][1] = matSige[4][2] = Mises

def SelementP1_3D(vdle, matCoord, vecMate, matSige) -> None:
#=======================================================================
#     calcul des efforts internes locaux pour une poutre 3D
#-----------------------------------------------------------------------
    hfz = hfy = E = A = G = Igz = Igy = Le = dx = dy = dz = b = h = J = float()
    E = vecMate[0]
    nu = vecMate[1]
    b = vecMate[2]
    h = vecMate[3]

    Igz = b * (h**3) / 12.0
    Igy = h * (b**3) / 12.0
    hfz = E * Igz
    hfy = E * Igy
    G = 0.5 * E / (1 + nu)
    A = b * h
    J = Igy + Igz

    dx = matCoord[1][0] - matCoord[0][0]
    dy = matCoord[1][1] - matCoord[0][1]
    dz = matCoord[1][2] - matCoord[0][2]
    Le = ((dx * dx) + (dy * dy) + (dz * dz))**0.5

    ke = np.zeros((12,12))
    T = np.zeros((12,12))

    EA_L = E * A / Le
    EIz_L3 = 12.0 * hfz / (Le**3)
    EIz_L2 = 6.0 * hfz / (Le**2)
    EIz_L1 = 4.0 * hfz / Le
    EIz_L1_half = 2.0 * hfz / Le
    EIy_L3 = 12.0 * hfy / (Le**3)
    EIy_L2 = 6.0 * hfy / (Le**2)
    EIy_L1 = 4.0 * hfy / Le
    EIy_L1_half = 2.0 * hfy / Le
    GJ_L = G * J / Le

    # Axial
    ke[0][0] = ke[6][6] = EA_L
    ke[0][6] = ke[6][0] = -EA_L

    # Bending v/rz (autour de z)
    ke[1][1] = ke[7][7] = EIz_L3
    ke[1][7] = ke[7][1] = -EIz_L3
    ke[1][5] = ke[5][1] = EIz_L2
    ke[1][11] = ke[11][1] = EIz_L2
    ke[5][7] = ke[7][5] = -EIz_L2
    ke[7][11] = ke[11][7] = -EIz_L2
    ke[5][5] = ke[11][11] = EIz_L1
    ke[5][11] = ke[11][5] = EIz_L1_half

    # Bending w/ry (autour de y)
    ke[2][2] = ke[8][8] = EIy_L3
    ke[2][8] = ke[8][2] = -EIy_L3
    ke[2][4] = ke[4][2] = -EIy_L2
    ke[2][10] = ke[10][2] = -EIy_L2
    ke[4][8] = ke[8][4] = EIy_L2
    ke[8][10] = ke[10][8] = EIy_L2
    ke[4][4] = ke[10][10] = EIy_L1
    ke[4][10] = ke[10][4] = EIy_L1_half

    # Torsion
    ke[3][3] = ke[9][9] = GJ_L
    ke[3][9] = ke[9][3] = -GJ_L

    # matrice T
    lvec = np.array([dx, dy, dz], dtype=float) / Le
    ref = np.array([0.0, 0.0, 1.0], dtype=float)
    if abs(np.dot(lvec, ref)) > 0.999:
        ref = np.array([0.0, 1.0, 0.0], dtype=float)
    mvec = np.cross(lvec, ref)
    mnorm = np.linalg.norm(mvec)
    if mnorm == 0:
        raise ValueError("Impossible de construire un repère local orthonormé pour l'élément.")
    mvec /= mnorm
    nvec = np.cross(mvec, lvec)
    nvec /= np.linalg.norm(nvec)
    R = np.vstack((lvec, mvec, nvec))
    for block in (0, 6):
        T[block:block+3, block:block+3] = R
    for block in (3, 9):
        T[block:block+3, block:block+3] = R

    qloc = T @ vdle
    vecFe = ke @ qloc

    # effort normal #
    matSige[0][0] = vecFe[0]
    matSige[0][1] = vecFe[6]

    # effort tranchant Ty #
    matSige[1][0] = vecFe[1]
    matSige[1][1] = vecFe[7]

    # effort tranchant Tz #
    matSige[2][0] = vecFe[2]
    matSige[2][1] = vecFe[8]

    # moment de torsion #
    matSige[3][0] = vecFe[3]
    matSige[3][1] = vecFe[9]

    # moment flechissant Mfy #
    matSige[4][0] = -vecFe[4]
    matSige[4][1] = vecFe[10]

    # moment flechissant Mfz #
    matSige[5][0] = -vecFe[5]
    matSige[5][1] = vecFe[11]

    if matSige.shape[0] >= 7:
        area = A if A != 0 else 1.0
        c_y = h / 2.0
        c_z = b / 2.0
        r_t = max(b, h) / 2.0
        for idx in range(2):
            N = matSige[0][idx]
            Ty = matSige[1][idx]
            Tz = matSige[2][idx]
            Mt = matSige[3][idx]
            Mfy = matSige[4][idx]
            Mfz = matSige[5][idx]

            sigma_axial = N / area
            sigma_bend_y = (Mfz * c_y / Igz) if Igz != 0 else 0.0
            sigma_bend_z = (Mfy * c_z / Igy) if Igy != 0 else 0.0
            sigma_norm = sigma_axial + sigma_bend_y + sigma_bend_z

            shear_y = 1.5 * Ty / area
            shear_z = 1.5 * Tz / area
            shear_t = (Mt * r_t / J) if J != 0 else 0.0
            tau_eq = (shear_y**2 + shear_z**2 + shear_t**2)**0.5

            matSige[6][idx] = (sigma_norm**2 + 3.0 * (tau_eq**2))**0.5
    

def gradient(type, nelt, ndle, ndln, nnel, ndim, nsig, nphy, ddl, matMate, vecKMate, matCorg, nelem, sigma):
    """
    =======================================================================
    calcul des contraintes aux noeuds selon le type d'�l�ments
    -----------------------------------------------------------------------
    """
    i = j = k = n = ieq = m = km =iel = 0
    vdle = [0] * ndle
    vecMate = [0] * nphy
    matSige = np.zeros((nsig, nnel),dtype=float)
    vcore = np.zeros((nnel, ndim), dtype=float)

    for iel in range(nelt):
        km = int(vecKMate[iel])
        for i in range(nphy):
            vecMate[i] = matMate[km-1][i]
        m = 0
        for j in range(nnel):
            n = nelem[iel][j]
            for k in range(ndim):
                vcore[j][k] = matCorg[n-1][k]
            for k in range(ndln):
                ieq = (n - 1) * ndln + k
                vdle[m] = ddl[ieq]
                m += 1
        match type:
            case 1:         
                SelemT3_axi(vdle, vcore, vecMate, matSige)
            case 2:
                SelemQ4_axi(vdle,vcore, vecMate, matSige)
            case 3:
                SELEMP1(vdle,vcore, vecMate, matSige)
            case 4:
                SelemT3(vdle, vcore, vecMate, matSige)
            case 13:
                SelementP1_3D(vdle, vcore, vecMate, matSige)
        for k in range(nsig):
            for j in range(nnel):
                sigma[k,j,iel] = matSige[k][j]


# sigma : tableau (nsig, nb_nodes_by_elements, nb_elements)
# table_connectivity : (nb_elements, nb_nodes_by_elements), numérotation 1-based
# nnt : nombre total de nœuds globaux
# nsig : nombre de composantes de contrainte

def compute_sigma_node(sigma, table_connectivity, nb_nodes):
    nsig, nnel, nelt = sigma.shape
    sigma_sum = np.zeros((nb_nodes, nsig), dtype=float)
    nodedup = np.zeros(nb_nodes, dtype=int)

    for iel in range(nelt):
        for j in range(nnel):
            n_global = int(table_connectivity[iel, j]) - 1
            sigma_sum[n_global, :] += sigma[:, j, iel]
            nodedup[n_global] += 1

    with np.errstate(divide='ignore', invalid='ignore'):
        sigma_avg = np.where(nodedup[:, None] > 0, sigma_sum / nodedup[:, None], 0.0)
    return sigma_avg