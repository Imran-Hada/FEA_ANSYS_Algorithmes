import numpy as np

#  Fonction permettant la création d'un élément T3 axisymetrique

def elementP1(matCoord, vecMate, matke, vecFe=0, iel=0) -> None:
#=======================================================================
#     calcul de la matrice de rigidit� �l�mentaire
#     El�ment poutre formulation mince
#-----------------------------------------------------------------------
    ### ---- Paramètres & Constantes ----------- ### 
    hf = E = A = Ig = Le = dx = dy = b = h = float()

    E = vecMate[0] # Module d'Young
    b = vecMate[1] # Largeur de poutre
    h = vecMate[2] # hauteur de poutre

    A = b * h # section de la poutre
    Ig = (b * h * h * h )/ 12 # Moment quadratique //ajouter un if au cas où la poutre est circulaire
    hf = E * Ig

    dx = float(matCoord[1][0] - matCoord[0][0]) # xj - xi
    dy = float(matCoord[1][1] - matCoord[0][1]) # yj - yi
    Le = float(((dx * dx) + (dy * dy))**(1/2)) #Longueur de l'élément en absolue

    cos = float(dx / Le)
    sin = float(dy / Le)

    ke = np.zeros((6, 6)) # matrice de rigidité locale

    ## -- matrice de rigidé de membrane -- ##
    ke[0][0] = ke[3][3] = E * A / Le
    ke[0][3] = ke[3][0] = -E * A / Le

    ## -- Matrice de Flexion -- ##
    ke[1][1] = ke[4][4] = 12 * hf / ((Le)**3)
    ke[1][2] = ke[2][1] = ke[1][5] = ke[5][1] = 6*hf / ((Le)**2)
    ke[2][2] = ke[5][5] = 4 * hf/Le

    ke[1][4] = ke[4][1] = -12 * hf / ((Le)**3)
    ke[2][4] = ke[4][2] = ke[4][5] = ke[5][4] = -6 * hf / ((Le)**2)
    ke[2][5] = ke[5][2] = 2 * hf / Le

    ## --- Matrice d'orientation --- ##
    matT = np.zeros((6,6))

    matT[0][0] = matT[1][1] = matT[3][3] = matT[4][4] = cos
    matT[0][1] = matT[3][4] = -sin
    matT[1][0] = matT[4][3] = sin
    matT[2][2] = matT[5][5] = 1

    matke[:,:] = np.dot((np.dot(matT.T, ke)), matT) # matke[:,:] cette écriture est nécessaire pour garder l'ancien objet et ne pas le ré affecter sinon il aura juste une portée locale (dans la fonction)

def elementP1_3D(matCoord, vecMate, matke, vecFe=0, iel=0) -> None:
#=======================================================================
#     calcul de la matrice de rigidit� �l�mentaire
#     El�ment poutre en 3D formulation mince
#-----------------------------------------------------------------------
    ### ---- Paramètres & Constantes ----------- ### 
    hfz = hfy = E = A = G = Igz = Igy = Le = dx = dy = dz = b = h = J = float()
    E = vecMate[0] #Module d'Young
    nu = vecMate[1] #coefficient de poisson
    b = vecMate[2] #largeur
    h = vecMate[3]  #hauteur

    Igz = b * (h**3) / 12 # Moment quadratique suivant z (en forme rectangulaire)
    Igy = h * (b**3) / 12 # Moment quadratique suivant y (en forme rectangulaire)

    hfz = E * Igz
    hfy = E * Igy

    G = 0.5 * E / (1 + nu) #module de coulomb
    A = b * h  # section poutre

    J = Igy + Igz # Moment polaire d'inertie géométrique

    dx = matCoord[1][0] - matCoord[0][0]
    dy = matCoord[1][1] - matCoord[0][1]
    dz = matCoord[1][2] - matCoord[0][2]

    Le = ((dx * dx) + (dy * dy) + (dz * dz))**0.5

    ### ==================== Matrice de rigidité de membrane ==================================== ###
    ke = np.zeros((12,12))
    T = np.zeros((12, 12))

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

    # ====== Composante Membrane =====#
    ke[0][0] = ke[6][6] = EA_L
    ke[0][6] = ke[6][0] = -EA_L

    ### ===================== Flexion dans le plan x-y (déplacements v, rotations rz) ============================ ###
    ke[1][1] = ke[7][7] = EIz_L3
    ke[1][7] = ke[7][1] = -EIz_L3
    ke[1][5] = ke[5][1] = EIz_L2
    ke[1][11] = ke[11][1] = EIz_L2
    ke[5][7] = ke[7][5] = -EIz_L2
    ke[7][11] = ke[11][7] = -EIz_L2
    ke[5][5] = ke[11][11] = EIz_L1
    ke[5][11] = ke[11][5] = EIz_L1_half

    ### ===================== Flexion dans le plan x-z (déplacements w, rotations ry) ============================ ###
    ke[2][2] = ke[8][8] = EIy_L3
    ke[2][8] = ke[8][2] = -EIy_L3
    ke[2][4] = ke[4][2] = -EIy_L2
    ke[2][10] = ke[10][2] = -EIy_L2
    ke[4][8] = ke[8][4] = EIy_L2
    ke[8][10] = ke[10][8] = EIy_L2
    ke[4][4] = ke[10][10] = EIy_L1
    ke[4][10] = ke[10][4] = EIy_L1_half

    ## ==== Composantes rotation x (torsion) ===== ##
    ke[3][3] = ke[9][9] = GJ_L
    ke[3][9] = ke[9][3] = -GJ_L

    # matrice T #
    lvec = np.array([dx, dy, dz], dtype=float) / Le
    ref = np.array([0.0, 0.0, 1.0], dtype=float)
    if abs(np.dot(lvec, ref)) > 0.999:  # choisir une référence non colinéaire
        ref = np.array([0.0, 1.0, 0.0], dtype=float)
    mvec = np.cross(lvec, ref)
    mnorm = np.linalg.norm(mvec)
    if mnorm == 0:
        raise ValueError("Impossible de construire un repère local orthonormé pour l'élément.")
    mvec /= mnorm
    nvec = np.cross(mvec, lvec)
    nvec /= np.linalg.norm(nvec)
    R = np.vstack((lvec, mvec, nvec)) # empile des tableaux verticalement
    for block in (0, 6):
        T[block:block+3, block:block+3] = R
    for block in (3, 9):
        T[block:block+3, block:block+3] = R
	
    matke[ : , : ] = T.T @ ke @ T

def elementT3(matCoord, vecMate, matke, vecFe=0,c=0) -> None:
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

    # ---------  Matrices B et D -----------------#
    matB = np.zeros((3,6))
    matD = np.zeros((3,3))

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
    
    # override D with correct plane-stress form and build stiffness with |A|
    fac = float(E / (1.0 - nu*nu))
    matD[0][0] = fac
    matD[0][1] = fac * nu
    matD[1][0] = fac * nu
    matD[1][1] = fac
    matD[2][2] = fac * (1.0 - nu) / 2.0

    matke[:, :] = (abs(A) * epaisseur) * (matB.T @ (matD @ matB))

def elementT3_axi(matCoord, vecMate, matke, vecFe=0,c=0) -> None:
    """
    créer un élément T3 axi les paramètres sont les suivants
    c = 
    matCoord = les cordonnées des points 
    vecMate = les propriétés matériaux
    matKe = matrice de rigidité élémentaire
    vecFe = vecteur force
    """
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
    # 1ère et 2ième colonne
    matB[0][0] = matB[3][1] = b1 / (2*A)
    matB[1][0] = N1 / rmoy   #matB[2][0] = N1 / rmoy
    matB[3][0] = matB[2][1] = c1 / (2*A) #matB[3][0] = matB[1][1] = c1 / (2*A)
    # 3ième et 4ième colonne
    matB[0][2] = matB[3][3] = b2 / (2*A) 
    matB[1][2] = N2 / rmoy # matB[2][2] = N2 / rmoy
    matB[3][2] =  c2 / (2*A) #matB[3][2] = matB[1][3] = c2 / (2*A)
    # 5ième et 6ième colonne
    matB[2][3] = c2 / (2*A)
    matB[0][4] = matB[3][5] = b3 / (2*A)
    matB[1][4] = N3 / rmoy #matB[2][4] = N3 / rmoy
    matB[3][4] = matB[2][5] = c3 / (2*A) #matB[3][4] = matB[1][5] = c3 / (2*A)
    # Calcul de la matrice D
    matD = np.zeros((4,4))
    E = float(vecMate[0])
    nu = float(vecMate[1])
    pi = np.pi
    matD[0][0] = matD[1][1] = matD[2][2] = (E * (1 - nu)) / ((1 + nu)*(1 - 2 * nu))
    matD[0][1] = matD[0][2] = matD[1][0] = matD[1][2] = matD[2][0] = matD[2][1] = (E * nu)/((1 + nu)*(1 - 2 * nu))
    matD[3][3] = (E * (1 - (2 * nu))) / (2 * (1 + nu) * (1 - 2 * nu))
    #Calcul de la matrice Ke
    ke = np.zeros((6,6))
    ke = np.dot((np.dot(matB.T,matD)), matB)
    matke [:,:] = (2 * pi * rmoy * A) * ke
    #return matke

def elementQ4_axi(matCoord, vecMate, matke, vecFe=0,c=0) -> None:
    """
        créer un élément Q4 les paramètres sont les suivants
        c = 
        matCoord = les cordonnées des points 
        vecMate = les propriétés matériaux
        matKe = matrice de rigidité élémentaire
        vecF

    """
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
    # - Vecteurs - #
    ksi = np.zeros((gauss_point))
    etain = np.zeros((gauss_point))
    N = np.zeros((gauss_point))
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

    # - Remplissage de la matrice ke - #
    # Reset element stiffness before Gauss integration
    matke.fill(0.0)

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
        # calcul de la matrice #
        matKtemp = np.zeros((8,8))
        matKtemp = np.dot((np.dot(matB.T, matD)), matB)
        # accumulate Gauss point contribution
        matke[:, :] += (detJ * 2 * pi * r) * matKtemp

    print(matB)
    #print(matke)
