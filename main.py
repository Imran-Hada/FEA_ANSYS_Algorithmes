import numpy as np
import Elements
import Tools
import Gradient
import sys
import csv
import pandas as pd

def main():
    """
    Les paramètres : 
    nb_nodes = nombre de noeuds
    nb_elements = nombre d'éléments
    num_material = numero du matériau
    nb_physics = nombre de paramètres physiques
    prob_Dimension = dimension du prob ici 2
    nb_nodes_by_elements = nombre de noeud par éléments (peut-être)
    """

    ### CONSTANTES ####
    n = type = nb_nodes = nb_elements = num_material = nb_physics = prob_dimension = nb_nodes_by_elements = dof_per_node = dof_Total = ieq = nsig = asc = idasc = fstream_inp = out = 0
    ligne = str()
    titre = str()
    delim = '\n'
    header = []
#==================================================================================================================================================================================
    try:   
        with open("input/plaque_troue.inp","r") as file:
            #### LECTURE DU FICHIER assisgnation de la premiere ligne à la variable "titre" et du du numéro du probleme à la variable "type"
            titre = file.readline().strip(delim) # lit la première ligne "AXYSYMETRIQUE" et passe à la ligne suivante
            file.readline().strip(delim) # lit la deuxième ligne "TYPE" et passe à la ligne suivante
            type = int(file.readline().strip(delim)) # lit le chiffre "1" et l'assigne à la variable puis passe à la ligne suivante
            file.readline().strip(delim) # lit la ligne "paramètres" et passe à la ligne suivante

    #Exception si on ne trouve pas le fichier T3.txt
            match type:
                case 1:
                    #### CHOIX DES PROPRIETES SELON LE TYPE DE PROBLEME ###
                    prob_dimension = 2    #dimension de l'étude
                    nb_nodes_by_elements = 3    #nombre de noeuds par éléments
                    dof_per_node = 2    #degré de liberté par noeuds
                    nsig = 5
                    header = ["Element", "Node", "N", "V", "Szz", "Srz", "Mises"]
                case 2:
                    #### CHOIX DES PROPRIETES SELON LE TYPE DE PROBLEME ###
                    prob_dimension = 2    #dimension de l'étude
                    nb_nodes_by_elements = 4    #nombre de noeuds par éléments
                    dof_per_node = 2    #degré de liberté par noeuds
                    nsig = 5
                    header = ["Element", "Node", "Srr", "Stt", "Szz", "Srz", "Mises"]
                case 3:  #poutre
                    prob_dimension = 2
                    nb_nodes_by_elements = 2
                    dof_per_node = 3
                    nsig = 3
                    header = ["Element", "Node", "Sxx", "St", "Sflexion"]
                case 4:  #T3
                    prob_dimension = 2
                    nb_nodes_by_elements = 3
                    dof_per_node = 2
                    nsig = 7    
                    header = ["Element", "Node", "Sxx", "Syy", "Sxy", "Mises", "S1", "S2", "Ed"]
                case 13:  #Poutre 3D
                    prob_dimension = 3
                    nb_nodes_by_elements = 2
                    dof_per_node = 6
                    nsig = 7    
                    header = ["Element", "Node", "N", "Ty", "Tz", "Mt", "Mfy", "Mfz", "Mises"]      
                case _:
                    ### EXCEPTION ####
                    print("entrez un type valide")
                    sys.exit(0)  #on quitte le script

#==================================================================================================================================================================================
                ### DEFINITION DES PARAMETRES ###
            nb_nodes, nb_elements, num_material, nb_physics = map(int, file.readline().split()) #assignation des paramètres à leur variable dans l'ordre de la ligne sur le fichier text
            dof_Total = nb_nodes * dof_per_node #nombre de degré de liberté totale qui est égale au nombre de noeud * nombre de degré de liberté par noeud
            matCoord = np.zeros((nb_nodes, prob_dimension))
            file.readline().strip(delim) # lit et passe la ligne "node"

#==================================================================================================================================================================================
            #######  DEFINITION DES COORDONNEES NODALES ####
            #rempli pour chaque noeuds les coordonnes, la premiere boucle est le numéro de noeud la deuxieme les coordonnées x,y
            for i in range(nb_nodes):
                ligne = file.readline().split()       # lire la première ligne etdes noeuds en "split()" à la variable ligne (crée donc une liste avec les 3 noeuds)
                n = int(ligne[0])                  # premier nombre = numéro du nœud
                valeurs = list(map(float, ligne[1:1+prob_dimension]))  # prob_dimension valeurs suivantes
                matCoord[n-1] = valeurs  
            file.readline().strip(delim) # Lit et passe la ligne "Elements"

#==================================================================================================================================================================================            
            ### CONNECTIVITE DES ELEMENTS ###
            table_connectivity = np.zeros((nb_elements, nb_nodes_by_elements), dtype=int) #creation de la matrice élémentaire
            # affectation des materiaux
            kMat = []   #vecteur matériaux ici égal à 1 car il n'y a qu'un seul matériau
            cote = []   # ?
            # remplissage de la matrice élémentaire
            for i in range(nb_elements):
                ligne = file.readline().split() # Lit la ligne avec tout les noeuds et matériaux constituant l'élément et le stock dans la variable ligne
                n = int(ligne[0]) # récupère le numéro de l'élément 
                valeurs = list(map(float, ligne[1:1+nb_nodes_by_elements])) # récupère les numéros des noeuds constituant l'éléments
                table_connectivity[n-1] = valeurs #on stock les noeuds dans un tableau de connectivité
                id_mat = int(ligne[1+nb_nodes_by_elements])
                kMat.append(id_mat) # stock le matériau de l'élément dans kMat
                cote.append(id_mat) # stock le matériau de l'élément dans kMat
            file.readline().strip(delim) # Lit et passe la ligne "Proprietes"

#==================================================================================================================================================================================            
            ### PROPRIETEES ###
            matMate = np.zeros((num_material,nb_physics))  # Matrice contenant les propriétés physiques de l'étude
            # affectation des propriétés
            for i in range(num_material): 
                ligne = file.readline().split() # Lit la ligne avec les propriétés et sépare les variables avec split pour créer une liste d'éléments dans ligne
                matMate[i,:] = list(map(float, ligne[1:nb_physics+1])) # stock les paramètres dans propriétés physiques dans matMate
            file.readline().strip(delim) # Lit et passe la ligne CL

#==================================================================================================================================================================================            
            ### CREATION DES MATRICES DE CL ###
            matIndice = np.zeros((nb_nodes, dof_per_node))
            matValeur_DoF = np.zeros((nb_nodes, dof_per_node))
            # Paramètre pour compter le nombre de DOF bloqués
            nb_dof_blocked = 0
            #Lecture et affectation des CL
            for i in range(nb_nodes*3):
                ligne = file.readline().split() #lit les cl et les stocke dans une liste dans ligne
                if (ligne[0] =="-9999"):
                    break
                n = int(ligne[0])
                matIndice[n-1, :] = list(map(int, ligne[1:1 + dof_per_node])) #indice des noeuds
                matValeur_DoF[n-1, :] = list(map(float, ligne[1+dof_per_node:1+2*dof_per_node]))#degré de liberté appliqué on récupère les ddl
                for j in range((dof_per_node*2)+1): # on compte le nombre de CL imposé dans la ligne la taille du range est de (ddl*2)+1 car il y a autant de dof que de dimension du probleme + le numéro de noeud
                    if(ligne[j] == '1'):
                        nb_dof_blocked += 1
            matBlocked_nodes = np.zeros((nb_dof_blocked, dof_Total)) ## declaration de la matrice des noeud blockés
            file.readline().strip(delim) #On lit et passe la ligne "Sollicitation"

#==================================================================================================================================================================================            
            ### SOLLICITATIONS ###
            #  F est de taille 12x1 et contient tous les efforts FX et FY à la suite pour les 8 noeuds
            vect_Force = np.zeros((dof_Total)) # vecteur 16x1 car il y a 8 noeuds et 2DDL par noeud
            # Lecture et affectiation de F
            for i in range(nb_nodes):
                ligne = file.readline().split() # on stocke le vecteur force en split() de plusieurs variable dans la variable ligne
                if (ligne[0] =="-9999"):
                    break
                n = int(ligne[0]) # on récupère le numéro du noeud
                for j in range(dof_per_node):
                    ieq = (n - 1)*dof_per_node+j #position en x ou y du noeud dans le vecteur F() selon son numéro
                    vect_Force[ieq] = float(ligne[j+1]) #on stocke les valeurs des forces Fx et FY dans leurs places associés dans le vecteur force 

#==================================================================================================================================================================================            
        ### Exception pas de fichiers à écrire ###
    except FileNotFoundError:
        print("Le fichier T3 est introuvable.")
#==================================================================================================================================================================================           
            ### CREATION DES PARAMETRES ###
    dof_total_by_elements = nb_nodes_by_elements * dof_per_node
    i = h = id = km = 0
    matKe = np.zeros((dof_total_by_elements, dof_total_by_elements)) # Matrice élémentaire
    matKg = np.zeros((dof_Total,dof_Total)) # Matrice de rigidité globale
    vect_Force_elementaire = np.zeros((dof_total_by_elements,1)) #vecteur 6x1
    vecMate = np.zeros((nb_physics,1),float) #vecteur 2x1 des propriétés matériaux
    matVcore = np.zeros((nb_nodes_by_elements, prob_dimension)) #matrice (3,2)
    vecLoce = np.zeros((dof_total_by_elements), dtype=int)
    vfg0 = np.zeros((dof_Total))

#==================================================================================================================================================================================           
    ### -- BOUCLE SUR LES ELEMENTS --##
    for iel in range(nb_elements): # On itère sur chaque éléments
        with open("matrice_K.csv", "a", encoding="utf-8") as fichier:
            km = int(kMat[iel]) # matrice 6x1 constitué de 1 -> on récupère le matériau associé et on l'affecte à km
            for i in range(nb_physics):
                vecMate[i] = matMate[km-1][i] # on recopie les propriétés matériaux de matMate dans le vecteur locale
            h = 0 #initialisation de l'indice des noeuds locaux
            for j in range(nb_nodes_by_elements): # boucle sur les noeuds locaux
                n = int(table_connectivity[iel][j])  # On choisis un chiffre sur la table de connectivité
                id = (n - 1)* dof_per_node
                for k in range(dof_per_node):
                    vecLoce[h] = id + k # vecLoce sert à définir la position des noeuds sur la matrice globale matKg
                    h = h + 1
                for k in range(prob_dimension):
                    matVcore[j][k] = matCoord[n-1][k]
            if(type == 1):
                Elements.elementT3_axi(matVcore, vecMate, matKe, vect_Force_elementaire, iel)
            elif(type == 2):
                Elements.elementQ4_axi(matVcore, vecMate, matKe, vect_Force_elementaire, iel)
            elif(type == 3):
                Elements.elementP1(matVcore, vecMate, matKe, vect_Force_elementaire, iel)
            elif(type == 4):
                Elements.elementT3(matVcore, vecMate, matKe, vect_Force_elementaire, iel)
            elif(type == 13):
                Elements.elementP1_3D(matVcore, vecMate, matKe, vect_Force_elementaire, iel)
            fichier.write("Matrice"+str(iel+1))
            fichier.write('\n')
            np.savetxt(fichier, matKe, delimiter=";", fmt="%.0f")
            fichier.write('\n')
            Tools.assemblage(vecLoce, matKe, vect_Force_elementaire, matKg, vect_Force)
    vfg0 = vect_Force
    #print(vecLoce)
    np.savetxt("Results/matrice_kg.csv", matKg, delimiter=";", fmt="%.2f")

#================================================================================================================================#
    ## Sauvegarde de la matrice globale pour le calcul des réactions ##                                  
    id = 0
    for i in range(nb_nodes):
        for j in range(dof_per_node):
            if(matIndice[i][j] == 1):
                ieq = i * dof_per_node + j
                for k in range (dof_Total):
                    matBlocked_nodes[id][k] = matKg[ieq][k]
                id += 1
    Tools.modifKF(matIndice, matValeur_DoF, matKg, vect_Force)
    np.savetxt("Results/matrice_kg_modif.csv", matKg, delimiter=";", fmt="%.2f")

#================================================================================================================================#
    ### Résolution du système [K]{u} = {F} ### 
    vecDdl = np.zeros((dof_Total)) #Vecteur Global
    vecDdl = np.linalg.solve(matKg, vect_Force) # Calcul de {U} = [K]-1 * {F}  directement avec la fonction linlag.solve de numpy. Possibilité d'utiliser la fonction manuelle de la ligne suivante
    #vecDdl = Tools.solver_gauss_np(matKg, vect_Force)  # Fonction manuelle faite dans Tools qui donne le même résultat que celle du dessus
    #print(vecDdl)

# ===============================================================================================================================#
    ### Impression des déplacements ###
    with open(f"Results/deplacements_{titre}.csv","w", newline="", encoding="utf-8") as dpl:
        writer = csv.writer(dpl, delimiter=";")
        writer.writerow(["noeuds"] + [f"deplacement_{k+1}" for k in range(dof_per_node)])
        for i in range(nb_nodes):
            row = [i+1] + [None] * dof_per_node # créer un tableau de taille (nombre_noeud * (nombre_noeuds_par_éléments))
            for j in range(dof_per_node):
                ieq = i * dof_per_node + j
                row [j + 1] = vecDdl[ieq]
            writer.writerow(row)

# ===============================================================================================================================#
    ### Calcul de réactions ###
    somme = np.zeros((dof_per_node))
    id = 0
    react = np.zeros((dof_Total))
    for i in range(nb_nodes):
        h = 0
        for j in range(dof_per_node):
            if (matIndice[i][j] ==1):
                h += 1
                ieq = i * dof_per_node + j
                for k in range(dof_Total):
                    react[ieq] += matBlocked_nodes[id][k] * vecDdl[k]
                react[ieq] -= vfg0[ieq]
                id += 1
        if(h != 0):
            for j in range(dof_per_node):
                ieq = i * dof_per_node + j
                somme[j] += react[ieq]
    np.savetxt(f"Results/react_{titre}.csv", react, delimiter=";", fmt="%.2f")

# ===============================================================================================================================#
    ### Calcul de gradients ###
    sigma = np.zeros((nsig, nb_nodes_by_elements, nb_elements))
    Gradient.gradient(type, nb_elements, dof_total_by_elements, dof_per_node, nb_nodes_by_elements, prob_dimension, nsig, nb_physics, vecDdl, matMate, kMat, matCoord, table_connectivity, sigma)
    S = np.asarray(sigma)  # attendu: shape (nsig, nb_nodes_by_elements, nb_elements)
    
    # Contraintes dans les éléments #
    with open(f"Results/stress_Elements_{titre}.csv", "w", newline="", encoding="utf-8") as stress:
        writer = csv.writer(stress, delimiter=";")
        # En-tête
        writer.writerow(header)

        for iel in range(nb_elements):
            for j in range(nb_nodes_by_elements):
                # numéro global du nœud (fichier d'entrée 1-based)
                n = int(table_connectivity[iel][j])

                # récupère les nsig composantes dans l'ordre k = 0..nsig-1
                # indexation compatible ndarray (S[k, j, iel])
                vals = [float(S[k, j, iel]) for k in range(nsig)]

                # ligne: élément, nœud, σrr, σtt, σzz, σrz, Mises
                writer.writerow([iel + 1, n] + vals)
# ===============================================================================================================================#
    ### Calcul des valeurs moyennes aux noeuds ###
    with open(f"Results/stress_Nodes_{titre}.csv", "w", newline="", encoding="utf-8") as stress_nodes:
        writer_nodes = csv.writer(stress_nodes, delimiter=";")
        writer_nodes.writerow(["Node"] + header[2:])
        sigma_mean = Gradient.compute_sigma_node(sigma, table_connectivity, nb_nodes)
        for node_idx in range(nb_nodes):
            row = [node_idx + 1] + [float(val) for val in sigma_mean[node_idx]]
            writer_nodes.writerow(row)



if __name__ =="__main__":
    main()
