import numpy as np
import Elements

def assemblage(loce, matke, vfe, matkg, vfg):
    """
    assemblage d'une matrice et/ou d'un vecteur elementaire
    entrees
    loce    vecteur de localisation de l'element
    vke     matrice elementaire ke(pleine)
    vfe     vecteur elementaire fe
    sorties
    vkg     matrice globale (matrice pleine)
    vfg     vecteur sollicitations global
    """
    ndle = len(loce)
    i = 0
    j = 0
    for i in range(ndle):
        ig = int(loce[i])
        for j in range(ndle):
            jg = int(loce[j])
            matkg[ig][jg] += matke[i][j] # ici la matrice élémentaire ke sera "dispatché" dans la matrice globale kg grâce au emplacement de noeuds définis dans vecLoce pour chaque connectivité de matrice élémentaire
        vfg[ig] += vfe[i]

def modifKF(matIndice, valimp, matkg, vfg):
    """
#======================================================================
    imposition des conditions aux limites
    remarques: utilisation de la methode du terme diagonal dominant
#======================================================================
    """
    nnt, ndln = matIndice.shape   # nb_nodes, dof_per_node
    alfa = 1.0e40
    for i in range(nnt):
        for j in range(ndln):
            if (matIndice[i,j] == 1):
                ieq = i*ndln+j
                matkg[ieq][ieq] += alfa
                vfg[ieq] = valimp[i, j]* alfa

# ===========================================================================================

def solver_gauss_np(A, b):
    A = A.copy().astype(float)
    b = b.copy().astype(float)
    n = A.shape[0]
    # Élimination avant
    for k in range(n-1):
        if A[k, k] == 0.0:
            raise ZeroDivisionError(f"pivot nul à la ligne {k}")
        for i in range(k+1, n):
            cf = A[i, k]
            if cf != 0.0:
                cf /= A[k, k]
                b[i] -= cf * b[k]
                A[i, k+1:] -= cf * A[k, k+1:]
                A[i, k] = 0.0
    # Dernier pivot + remontée
    if A[-1, -1] == 0.0:
        raise ZeroDivisionError(f"pivot nul à la ligne {n-1}")
    x = np.zeros_like(b)
    x[-1] = b[-1] / A[-1, -1]
    for i in range(n-2, -1, -1):
        x[i] = (b[i] - A[i, i+1:] @ x[i+1:]) / A[i, i]
    return x

# ========================================================================================================================================================================#



