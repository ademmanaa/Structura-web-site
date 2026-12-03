import math
from flask import Flask, jsonify, render_template, request


app = Flask(__name__)


# Les appuis se trouvent aux extremites de la poutre. Chaque inconnue est
# conservee sous la forme (extremite, composante) pour pouvoir construire
# directement les trois equations d'equilibre.
TYPES_APPUI = {
    "none": [],
    "simple": ["Ry"],
    "pin": ["Rx", "Ry"],
    "fixed": ["Rx", "Ry", "M"],
}


# Lit un nombre fini et renvoie un message clair si une donnee est absente
# ou invalide.
def lire_nombre(donnees, nom):
    try:
        valeur = float(donnees[nom])
    except (KeyError, TypeError, ValueError):
        raise ValueError("La valeur « {} » doit etre un nombre.".format(nom))
    if not math.isfinite(valeur):
        raise ValueError("La valeur « {} » doit etre un nombre fini.".format(nom))
    return valeur


# Met les charges sous une forme commune et verifie que leurs positions sont
# dans les limites de la poutre.
def preparer_charges(charges, longueur):
    if not isinstance(charges, list) or len(charges) > 50:
        raise ValueError("Il faut fournir une liste de 0 a 50 charges.")

    forces = []
    moments = []
    reparties = []

    for charge in charges:
        if not isinstance(charge, dict):
            raise ValueError("Chaque charge doit etre un objet valide.")

        type_charge = charge.get("type")
        if type_charge == "force":
            x = lire_nombre(charge, "x")
            if not 0 <= x <= longueur:
                raise ValueError("La position d'une force doit etre entre 0 et L.")
            forces.append({
                "x": x,
                "fx": lire_nombre(charge, "fx"),
                "fy": lire_nombre(charge, "fy"),
            })
        elif type_charge == "moment":
            x = lire_nombre(charge, "x")
            if not 0 <= x <= longueur:
                raise ValueError("La position d'un moment doit etre entre 0 et L.")
            moments.append({"x": x, "m": lire_nombre(charge, "moment")})
        elif type_charge == "distributed":
            debut = lire_nombre(charge, "start")
            fin = lire_nombre(charge, "end")
            q_debut = lire_nombre(charge, "q_start")
            q_fin = lire_nombre(charge, "q_end")
            if not 0 <= debut < fin <= longueur:
                raise ValueError("Une charge repartie doit avoir 0 <= debut < fin <= L.")
            reparties.append({
                "start": debut,
                "end": fin,
                "q_start": q_debut,
                "q_end": q_fin,
            })
        else:
            raise ValueError("Type de charge inconnu.")

    return forces, moments, reparties


# Calcule la resultante verticale et son moment par rapport a l'origine
# d'une charge repartie lineaire entre son debut et sa fin.
def resultante_repartie(charge):
    largeur = charge["end"] - charge["start"]
    q0 = charge["q_start"]
    q1 = charge["q_end"]
    aire = largeur * (q0 + q1) / 2
    moment_local = largeur ** 2 * (q0 + 2 * q1) / 6
    moment_origine = charge["start"] * aire + moment_local
    return aire, moment_origine


# Resolution d'un systeme de trois equations par elimination de Gauss.
# La matrice peut avoir moins de trois inconnues; les lignes dependantes
# sont alors traitees correctement.
def resoudre_equilibre(matrice, second_membre, nombre_inconnues):
    if nombre_inconnues > 3:
        raise ValueError(
            "Cette configuration est hyperstatique (plus de 3 reactions inconnues). "
            "Le programme ne resout que les cas isostatiques."
        )

    augmente = []
    tolerance_lignes = []
    for ligne in range(3):
        # Met chaque equation a une echelle comparable (forces ou moments)
        # pour que la taille des charges ne masque pas un pivot valide.
        echelle = max([1.0] + [abs(v) for v in matrice[ligne]])
        coeffs = [v / echelle for v in matrice[ligne]]
        membre = second_membre[ligne] / echelle
        augmente.append(coeffs + [membre])
        tolerance_lignes.append(1e-10 * max(1.0, abs(membre)))
    tolerance = 1e-12
    pivot_lignes = []
    ligne_pivot = 0

    for colonne in range(nombre_inconnues):
        meilleur = max(
            range(ligne_pivot, 3),
            key=lambda ligne: abs(augmente[ligne][colonne]),
            default=ligne_pivot,
        )
        if ligne_pivot >= 3 or abs(augmente[meilleur][colonne]) <= tolerance:
            continue

        augmente[ligne_pivot], augmente[meilleur] = (
            augmente[meilleur],
            augmente[ligne_pivot],
        )
        tolerance_lignes[ligne_pivot], tolerance_lignes[meilleur] = (
            tolerance_lignes[meilleur],
            tolerance_lignes[ligne_pivot],
        )
        pivot = augmente[ligne_pivot][colonne]
        augmente[ligne_pivot] = [v / pivot for v in augmente[ligne_pivot]]
        tolerance_lignes[ligne_pivot] /= abs(pivot)

        for ligne in range(3):
            if ligne == ligne_pivot:
                continue
            facteur = augmente[ligne][colonne]
            tolerance_lignes[ligne] += abs(facteur) * tolerance_lignes[ligne_pivot]
            augmente[ligne] = [
                augmente[ligne][i] - facteur * augmente[ligne_pivot][i]
                for i in range(nombre_inconnues + 1)
            ]

        pivot_lignes.append((ligne_pivot, colonne))
        ligne_pivot += 1
        if ligne_pivot == 3:
            break

    for ligne in range(3):
        if (
            all(abs(augmente[ligne][col]) <= tolerance for col in range(nombre_inconnues))
            and abs(augmente[ligne][-1]) > tolerance_lignes[ligne]
        ):
            raise ValueError("Les charges ne peuvent pas etre equilibrees avec ces appuis.")

    if len(pivot_lignes) < nombre_inconnues:
        raise ValueError(
            "Les appuis ne stabilisent pas la poutre : les reactions ne sont pas "
            "determinables par les equations d'equilibre."
        )

    solution = [0.0] * nombre_inconnues
    for ligne, colonne in pivot_lignes:
        solution[colonne] = augmente[ligne][-1]
    return solution


# Calcule les reactions en appliquant somme Fx = 0, somme Fy = 0 et
# somme des moments en A = 0.
def calculer_reactions(longueur, appuis, forces, moments, reparties):
    inconnues = []
    positions = {"left": 0.0, "right": longueur}
    for extremite in ("left", "right"):
        for composante in TYPES_APPUI[appuis[extremite]]:
            inconnues.append((extremite, composante))

    charge_fx = sum(force["fx"] for force in forces)
    charge_fy = sum(force["fy"] for force in forces)
    moment_a = sum(force["x"] * force["fy"] for force in forces)
    moment_a += sum(moment["m"] for moment in moments)
    for charge in reparties:
        aire, moment_origine = resultante_repartie(charge)
        charge_fy += aire
        moment_a += moment_origine

    # Chaque colonne represente la contribution d'une reaction aux trois
    # equations d'equilibre.
    matrice = [[], [], []]
    for extremite, composante in inconnues:
        x_appui = positions[extremite]
        matrice[0].append(1.0 if composante == "Rx" else 0.0)
        matrice[1].append(1.0 if composante == "Ry" else 0.0)
        if composante == "M":
            matrice[2].append(1.0)
        elif composante == "Ry":
            matrice[2].append(x_appui)
        else:
            matrice[2].append(0.0)

    valeurs = resoudre_equilibre(
        matrice,
        [-charge_fx, -charge_fy, -moment_a],
        len(inconnues),
    )

    reactions = {
        "left": {"type": appuis["left"], "x": 0.0, "rx": 0.0, "ry": 0.0, "moment": 0.0},
        "right": {
            "type": appuis["right"],
            "x": longueur,
            "rx": 0.0,
            "ry": 0.0,
            "moment": 0.0,
        },
    }
    for (extremite, composante), valeur in zip(inconnues, valeurs):
        cle = {"Rx": "rx", "Ry": "ry", "M": "moment"}[composante]
        reactions[extremite][cle] = valeur
    return reactions


# Transforme les charges et les reactions en actions ponctuelles, puis
# calcule N, T et M a une coupure donnee.
def valeurs_coupure(x, cote, forces, moments, reparties, reactions):
    actions = []
    couples = []
    for extremite in ("left", "right"):
        reaction = reactions[extremite]
        actions.append((reaction["x"], reaction["rx"], reaction["ry"]))
        if reaction["moment"] != 0:
            couples.append((reaction["x"], reaction["moment"]))
    actions.extend((force["x"], force["fx"], force["fy"]) for force in forces)
    couples.extend((moment["x"], moment["m"]) for moment in moments)

    def est_a_gauche(position):
        if position < x:
            return True
        return cote == "right" and math.isclose(position, x, abs_tol=1e-10)

    normal = sum(fx for position, fx, _ in actions if est_a_gauche(position))
    tranchant = sum(fy for position, _, fy in actions if est_a_gauche(position))
    flexion = sum(
        fy * (x - position)
        for position, _, fy in actions
        if est_a_gauche(position)
    )
    flexion -= sum(valeur for position, valeur in couples if est_a_gauche(position))

    # La charge repartie agit seulement sur la portion comprise a gauche de
    # la coupure; son integration donne sa contribution a T et a M.
    for charge in reparties:
        debut = charge["start"]
        fin = charge["end"]
        q0 = charge["q_start"]
        pente = (charge["q_end"] - q0) / (fin - debut)
        d = min(max(x - debut, 0.0), fin - debut)
        if d == 0:
            continue
        aire = q0 * d + pente * d ** 2 / 2
        premier_moment_local = q0 * d ** 2 / 2 + pente * d ** 3 / 3
        tranchant += aire
        flexion += d * aire - premier_moment_local

    return normal, tranchant, flexion


# Construit les coefficients polynomiaux des equations de coupure sur un
# intervalle sans charge ponctuelle ni debut/fin de charge repartie.
def equations_intervalle(debut, fin, forces, moments, reparties, reactions):
    milieu = (debut + fin) / 2
    actions = []
    couples = []
    for extremite in ("left", "right"):
        reaction = reactions[extremite]
        actions.append((reaction["x"], reaction["rx"], reaction["ry"]))
        if reaction["moment"] != 0:
            couples.append((reaction["x"], reaction["moment"]))
    actions.extend((force["x"], force["fx"], force["fy"]) for force in forces)
    couples.extend((moment["x"], moment["m"]) for moment in moments)

    actions_gauche = [action for action in actions if action[0] < milieu]
    couples_gauche = [couple for couple in couples if couple[0] < milieu]
    n0 = sum(action[1] for action in actions_gauche)
    t = [sum(action[2] for action in actions_gauche), 0.0, 0.0]
    m = [
        -sum(couple[1] for couple in couples_gauche),
        0.0,
        0.0,
        0.0,
    ]

    for position, _, fy in actions_gauche:
        m[0] -= position * fy
        m[1] += fy

    for charge in reparties:
        if charge["start"] < milieu < charge["end"]:
            a = charge["start"]
            q0 = charge["q_start"]
            pente = (charge["q_end"] - q0) / (charge["end"] - a)

            # Integration de q(x) pour l'effort tranchant T(x).
            t[0] += -q0 * a + pente * a ** 2 / 2
            t[1] += q0 - pente * a
            t[2] += pente / 2

            # Integration de T(x) pour le moment flechissant M(x).
            m[0] += q0 * a ** 2 / 2 - pente * a ** 3 / 6
            m[1] += -q0 * a + pente * a ** 2 / 2
            m[2] += q0 / 2 - pente * a / 2
            m[3] += pente / 6

    return {
        "from": debut,
        "to": fin,
        "N": polynome([n0]),
        "T": polynome(t),
        "M": polynome(m),
    }


# Formate une equation avec les puissances de x, en supprimant les termes
# numeriquement nuls pour garder un affichage lisible.
def polynome(coefficients):
    termes = []
    for puissance, coefficient in enumerate(coefficients):
        if abs(coefficient) < 1e-10:
            continue
        signe = "-" if coefficient < 0 else "+"
        valeur = "{:.6g}".format(abs(coefficient))
        if puissance == 0:
            terme = valeur
        elif puissance == 1:
            terme = "{}*x".format(valeur)
        else:
            terme = "{}*x^{}".format(valeur, puissance)
        termes.append((signe, terme))

    if not termes:
        return "0"
    premier_signe, premier_terme = termes[0]
    resultat = ("-" if premier_signe == "-" else "") + premier_terme
    for signe, terme in termes[1:]:
        resultat += " {} {}".format(signe, terme)
    return resultat


# Cree les points des diagrammes avec des abscisses repetees aux charges
# ponctuelles afin de representer correctement les sauts.
def construire_diagrammes(longueur, forces, moments, reparties, reactions):
    ruptures = {0.0, longueur}
    ruptures.update(force["x"] for force in forces)
    ruptures.update(moment["x"] for moment in moments)
    for charge in reparties:
        ruptures.add(charge["start"])
        ruptures.add(charge["end"])
    ruptures = sorted(ruptures)
    points = {"N": [], "T": [], "M": []}
    intervalles = []
    pas_par_intervalle = 30

    for debut, fin in zip(ruptures[:-1], ruptures[1:]):
        if fin <= debut:
            continue
        intervalles.append(
            equations_intervalle(debut, fin, forces, moments, reparties, reactions)
        )
        for index in range(pas_par_intervalle + 1):
            x = debut + (fin - debut) * index / pas_par_intervalle
            cote = "right" if index == 0 else "left" if index == pas_par_intervalle else "inside"
            n, t, m = valeurs_coupure(x, cote, forces, moments, reparties, reactions)
            for nom, valeur in (("N", n), ("T", t), ("M", m)):
                points[nom].append({"x": x, "value": valeur})

    return points, intervalles


# Normalise l'ancien format des appuis d'extremite et le format etendu
# comprenant une liste d'appuis intermediaires.
def preparer_appuis(donnees, longueur):
    appuis = donnees.get("supports")
    if not isinstance(appuis, dict):
        raise ValueError("Il faut choisir les appuis de la poutre.")

    supports = []
    for extremite, x in (("left", 0.0), ("right", longueur)):
        type_appui = appuis.get(extremite)
        if type_appui not in TYPES_APPUI:
            raise ValueError("Type d'appui inconnu.")
        if type_appui != "none":
            supports.append({
                "id": extremite,
                "x": x,
                "type": type_appui,
                "label": "Gauche" if extremite == "left" else "Droite",
            })

    intermediaires = donnees.get("intermediate_supports", [])
    if not isinstance(intermediaires, list) or len(intermediaires) > 30:
        raise ValueError("Il faut fournir une liste de 0 a 30 appuis intermediaires.")
    for index, support in enumerate(intermediaires, 1):
        if not isinstance(support, dict):
            raise ValueError("Chaque appui intermediaire doit etre un objet valide.")
        x = lire_nombre(support, "x")
        type_appui = support.get("type")
        if not 0 < x < longueur:
            raise ValueError("Un appui intermediaire doit etre situe entre 0 et L.")
        if type_appui not in ("simple", "pin", "fixed"):
            raise ValueError("Type d'appui intermediaire inconnu.")
        supports.append({
            "id": str(support.get("id", "intermediate-{}".format(index))),
            "x": x,
            "type": type_appui,
            "label": "Appui {}".format(index),
        })

    supports.sort(key=lambda support: support["x"])
    for index, support in enumerate(supports):
        if index and math.isclose(support["x"], supports[index - 1]["x"], abs_tol=1e-10):
            raise ValueError("Deux appuis ne peuvent pas occuper la meme position.")
    return supports


def rang_matrice(lignes):
    matrice = [ligne[:] for ligne in lignes]
    if not matrice:
        return 0
    nombre_lignes = len(matrice)
    nombre_colonnes = len(matrice[0])
    rang = 0
    for colonne in range(nombre_colonnes):
        if rang >= nombre_lignes:
            break
        pivot = max(range(rang, nombre_lignes), key=lambda ligne: abs(matrice[ligne][colonne]), default=rang)
        if abs(matrice[pivot][colonne]) < 1e-10:
            continue
        matrice[rang], matrice[pivot] = matrice[pivot], matrice[rang]
        valeur = matrice[rang][colonne]
        matrice[rang] = [item / valeur for item in matrice[rang]]
        for ligne in range(nombre_lignes):
            if ligne == rang:
                continue
            facteur = matrice[ligne][colonne]
            matrice[ligne] = [
                matrice[ligne][i] - facteur * matrice[rang][i]
                for i in range(nombre_colonnes)
            ]
        rang += 1
        if rang == nombre_lignes:
            break
    return rang


def classifier_poutre(supports):
    contraintes = []
    rangements = {"simple": ("Ry",), "pin": ("Rx", "Ry"), "fixed": ("Rx", "Ry", "Rtheta")}
    for support in supports:
        for composante in rangements[support["type"]]:
            if composante == "Rx":
                contraintes.append([1.0, 0.0, 0.0])
            elif composante == "Ry":
                contraintes.append([0.0, 1.0, support["x"]])
            else:
                contraintes.append([0.0, 0.0, 1.0])
    rang = rang_matrice(contraintes)
    if rang < 3:
        return "hypostatique"
    if len(contraintes) == 3:
        return "isostatique"
    return "hyperstatique"


def resoudre_systeme(matrice, second_membre):
    taille = len(second_membre)
    echelles = []
    for i in range(taille):
        if matrice[i][i] <= 0:
            raise ValueError("La structure est instable : la rigidite est singuliere.")
        echelles.append(math.sqrt(matrice[i][i]))
    augmente = [
        [matrice[i][j] / (echelles[i] * echelles[j]) for j in range(taille)]
        + [second_membre[i] / echelles[i]]
        for i in range(taille)
    ]

    for colonne in range(taille):
        pivot = max(range(colonne, taille), key=lambda ligne: abs(augmente[ligne][colonne]))
        if abs(augmente[pivot][colonne]) < 1e-12:
            raise ValueError("La structure est instable : la rigidite est singuliere.")
        augmente[colonne], augmente[pivot] = augmente[pivot], augmente[colonne]
        facteur_pivot = augmente[colonne][colonne]
        augmente[colonne] = [valeur / facteur_pivot for valeur in augmente[colonne]]
        for ligne in range(taille):
            if ligne == colonne:
                continue
            facteur = augmente[ligne][colonne]
            augmente[ligne] = [
                augmente[ligne][i] - facteur * augmente[colonne][i]
                for i in range(taille + 1)
            ]
    return [augmente[i][-1] / echelles[i] for i in range(taille)]


def resoudre_poutre(longueur, supports, forces, moments, reparties, rigidites):
    points = {0.0, longueur}
    points.update(support["x"] for support in supports)
    points.update(force["x"] for force in forces)
    points.update(moment["x"] for moment in moments)
    for charge in reparties:
        points.update((charge["start"], charge["end"]))
    positions = sorted(points)
    indices = {position: index for index, position in enumerate(positions)}
    nombre_dofs = 3 * len(positions)
    matrice = [[0.0] * nombre_dofs for _ in range(nombre_dofs)]
    charges = [0.0] * nombre_dofs
    module, section, inertie = rigidites
    ea = module * section
    ei = module * inertie

    def ajouter_matrice(i, j, valeur):
        matrice[i][j] += valeur

    for noeud, (debut, fin) in enumerate(zip(positions[:-1], positions[1:])):
        largeur = fin - debut
        d0 = 3 * noeud
        d1 = 3 * (noeud + 1)
        axial = ea / largeur
        for ligne, colonne, valeur in (
            (d0, d0, axial), (d0, d1, -axial),
            (d1, d0, -axial), (d1, d1, axial),
        ):
            ajouter_matrice(ligne, colonne, valeur)
        indices_flexion = (d0 + 1, d0 + 2, d1 + 1, d1 + 2)
        coefficients = (
            (12, 6 * largeur, -12, 6 * largeur),
            (6 * largeur, 4 * largeur ** 2, -6 * largeur, 2 * largeur ** 2),
            (-12, -6 * largeur, 12, -6 * largeur),
            (6 * largeur, 2 * largeur ** 2, -6 * largeur, 4 * largeur ** 2),
        )
        facteur = ei / largeur ** 3
        for i in range(4):
            for j in range(4):
                ajouter_matrice(indices_flexion[i], indices_flexion[j], facteur * coefficients[i][j])

        charge = next(
            (item for item in reparties if item["start"] <= debut and fin <= item["end"]),
            None,
        )
        if charge:
            pente = (charge["q_end"] - charge["q_start"]) / (charge["end"] - charge["start"])
            q0 = charge["q_start"] + pente * (debut - charge["start"])
            q1 = charge["q_start"] + pente * (fin - charge["start"])
            charges[d0 + 1] += largeur * (7 * q0 + 3 * q1) / 20
            charges[d0 + 2] += largeur ** 2 * (q0 / 20 + q1 / 30)
            charges[d1 + 1] += largeur * (3 * q0 + 7 * q1) / 20
            charges[d1 + 2] -= largeur ** 2 * (q0 / 30 + q1 / 20)

    for force in forces:
        indice = 3 * indices[force["x"]]
        charges[indice] += force["fx"]
        charges[indice + 1] += force["fy"]
    for moment in moments:
        charges[3 * indices[moment["x"]] + 2] += moment["m"]

    composantes = {"simple": (1,), "pin": (0, 1), "fixed": (0, 1, 2)}
    bloques = set()
    for support in supports:
        base = 3 * indices[support["x"]]
        bloques.update(base + composante for composante in composantes[support["type"]])
    libres = [i for i in range(nombre_dofs) if i not in bloques]
    reduite = [[matrice[i][j] for j in libres] for i in libres]
    deplacements_libres = resoudre_systeme(reduite, [charges[i] for i in libres]) if libres else []
    deplacements = [0.0] * nombre_dofs
    for i, valeur in zip(libres, deplacements_libres):
        deplacements[i] = valeur
    residus = [
        sum(matrice[i][j] * deplacements[j] for j in range(nombre_dofs)) - charges[i]
        for i in range(nombre_dofs)
    ]

    reactions = []
    for support in supports:
        base = 3 * indices[support["x"]]
        reactions.append({
            **support,
            "rx": residus[base] if 0 in composantes[support["type"]] else 0.0,
            "ry": residus[base + 1] if 1 in composantes[support["type"]] else 0.0,
            "moment": residus[base + 2] if 2 in composantes[support["type"]] else 0.0,
        })
    return reactions


def valeurs_coupure_appuis(x, cote, forces, moments, reparties, reactions):
    actions = [(r["x"], r["rx"], r["ry"]) for r in reactions]
    actions.extend((f["x"], f["fx"], f["fy"]) for f in forces)
    couples = [(r["x"], r["moment"]) for r in reactions if r["moment"]]
    couples.extend((m["x"], m["m"]) for m in moments)

    def a_gauche(position):
        return position < x or (cote == "right" and math.isclose(position, x, abs_tol=1e-10))

    normal = sum(fx for position, fx, _ in actions if a_gauche(position))
    tranchant = sum(fy for position, _, fy in actions if a_gauche(position))
    flexion = sum(fy * (x - position) for position, _, fy in actions if a_gauche(position))
    flexion -= sum(valeur for position, valeur in couples if a_gauche(position))
    for charge in reparties:
        d = min(max(x - charge["start"], 0.0), charge["end"] - charge["start"])
        if not d:
            continue
        pente = (charge["q_end"] - charge["q_start"]) / (charge["end"] - charge["start"])
        aire = charge["q_start"] * d + pente * d ** 2 / 2
        premier_moment = charge["q_start"] * d ** 2 / 2 + pente * d ** 3 / 3
        tranchant += aire
        flexion += d * aire - premier_moment
    return normal, tranchant, flexion


def equations_intervalle_appuis(debut, fin, forces, moments, reparties, reactions):
    milieu = (debut + fin) / 2
    actions = [(r["x"], r["rx"], r["ry"]) for r in reactions]
    actions.extend((f["x"], f["fx"], f["fy"]) for f in forces)
    couples = [(r["x"], r["moment"]) for r in reactions if r["moment"]]
    couples.extend((m["x"], m["m"]) for m in moments)
    actions_gauche = [action for action in actions if action[0] < milieu]
    couples_gauche = [couple for couple in couples if couple[0] < milieu]
    n = [sum(action[1] for action in actions_gauche)]
    t = [sum(action[2] for action in actions_gauche), 0.0, 0.0]
    m = [-sum(couple[1] for couple in couples_gauche), 0.0, 0.0, 0.0]
    for position, _, fy in actions_gauche:
        m[0] -= position * fy
        m[1] += fy
    for charge in reparties:
        if charge["start"] < milieu < charge["end"]:
            a = charge["start"]
            q0 = charge["q_start"]
            pente = (charge["q_end"] - q0) / (charge["end"] - a)
            t[0] += -q0 * a + pente * a ** 2 / 2
            t[1] += q0 - pente * a
            t[2] += pente / 2
            m[0] += q0 * a ** 2 / 2 - pente * a ** 3 / 6
            m[1] += -q0 * a + pente * a ** 2 / 2
            m[2] += q0 / 2 - pente * a / 2
            m[3] += pente / 6
    return {
        "from": debut, "to": fin,
        "N": polynome(n), "T": polynome(t), "M": polynome(m),
        "_coefficients": {"N": n, "T": t, "M": m},
    }


def evaluer_polynome(coefficients, x):
    return sum(coefficient * x ** puissance for puissance, coefficient in enumerate(coefficients))


def racines_polynome(coefficients):
    coefficients = coefficients[:]
    while len(coefficients) > 1 and abs(coefficients[-1]) < 1e-12:
        coefficients.pop()
    if len(coefficients) == 1:
        return []
    if len(coefficients) == 2:
        return [-coefficients[0] / coefficients[1]]
    if len(coefficients) == 3:
        c, b, a = coefficients
        discriminant = b * b - 4 * a * c
        if discriminant < 0:
            return []
        racine = math.sqrt(max(0.0, discriminant))
        return [(-b - racine) / (2 * a), (-b + racine) / (2 * a)]
    return []


def maxima_diagrammes(intervalles):
    resultat = {}
    for nom in ("N", "T", "M"):
        candidats = []
        for intervalle in intervalles:
            coefficients = intervalle["_coefficients"][nom]
            derives = [index * coefficients[index] for index in range(1, len(coefficients))]
            for x in [intervalle["from"], intervalle["to"]] + racines_polynome(derives):
                if intervalle["from"] - 1e-10 <= x <= intervalle["to"] + 1e-10:
                    valeur = evaluer_polynome(coefficients, x)
                    candidats.append({"x": x, "value": valeur})
        resultat[nom] = max(candidats, key=lambda point: abs(point["value"])) if candidats else {
            "x": 0.0, "value": 0.0
        }
    return resultat


def valeurs_aux_appuis(supports, forces, moments, reparties, reactions):
    resultat = []
    for support in supports:
        x = support["x"]
        cote_gauche = "left" if x == 0 else "left"
        cote_droit = "right" if x == max((s["x"] for s in supports), default=0) else "right"
        normal_gauche, tranchant_gauche, moment_gauche = valeurs_coupure_appuis(
            x, cote_gauche, forces, moments, reparties, reactions
        )
        normal_droit, tranchant_droit, moment_droit = valeurs_coupure_appuis(
            x, cote_droit, forces, moments, reparties, reactions
        )
        resultat.append({
            "id": support["id"], "label": support["label"], "x": x,
            "N_left": normal_gauche, "N_right": normal_droit,
            "T_left": tranchant_gauche, "T_right": tranchant_droit,
            "M_left": moment_gauche, "M_right": moment_droit,
        })
    return resultat


# Verifie la requete, lance les calculs et renvoie les reactions, les
# equations de coupure et les points utilisables pour tracer les diagrammes.
def analyser(donnees):
    longueur = lire_nombre(donnees, "length")
    if longueur <= 0:
        raise ValueError("La longueur de la poutre doit etre positive.")

    supports = preparer_appuis(donnees, longueur)
    forces, moments, reparties = preparer_charges(donnees.get("loads"), longueur)
    type_poutre = classifier_poutre(supports)
    if type_poutre == "hypostatique":
        return {
            "length": longueur,
            "beam_type": type_poutre,
            "analysis_available": False,
            "warning": (
                "La poutre est hypostatique et instable : les appuis ne bloquent pas les trois "
                "mouvements de corps rigide. Les reactions et diagrammes ne sont pas uniques."
            ),
            "supports": supports,
        }

    # Le modele suppose une poutre uniforme : les rigidites constantes
    # n'affectent pas les reactions ni les diagrammes demandes.
    reactions = resoudre_poutre(
        longueur, supports, forces, moments, reparties, (1.0, 1.0, 1.0)
    )

    # Verifie l'equilibre global a partir des reactions et des charges saisies.
    residu_fx = sum(reaction["rx"] for reaction in reactions) + sum(force["fx"] for force in forces)
    residu_fy = sum(reaction["ry"] for reaction in reactions) + sum(force["fy"] for force in forces)
    moment_total = sum(
        reaction["x"] * reaction["ry"] + reaction["moment"] for reaction in reactions
    )
    moment_total += sum(force["x"] * force["fy"] for force in forces)
    moment_total += sum(moment["m"] for moment in moments)
    for charge in reparties:
        resultante, moment_charge = resultante_repartie(charge)
        residu_fy += resultante
        moment_total += moment_charge
    checks_equilibre = [
        {
            "label": "Équilibre horizontal (ΣFx = 0)",
            "passed": abs(residu_fx) <= 1e-7 * max(1.0, sum(abs(r["rx"]) for r in reactions) + sum(abs(f["fx"]) for f in forces)),
            "detail": "Résidu : {:.6g} N".format(residu_fx),
        },
        {
            "label": "Équilibre vertical (ΣFy = 0)",
            "passed": abs(residu_fy) <= 1e-7 * max(1.0, sum(abs(r["ry"]) for r in reactions) + sum(abs(f["fy"]) for f in forces) + sum(abs(resultante_repartie(c)[0]) for c in reparties)),
            "detail": "Résidu : {:.6g} N".format(residu_fy),
        },
        {
            "label": "Équilibre des moments (ΣM = 0)",
            "passed": abs(moment_total) <= 1e-7 * max(1.0, sum(abs(r["x"] * r["ry"]) + abs(r["moment"]) for r in reactions) + sum(abs(f["x"] * f["fy"]) for f in forces) + sum(abs(m["m"]) for m in moments) + sum(abs(resultante_repartie(c)[1]) for c in reparties)),
            "detail": "Résidu : {:.6g} N.m".format(moment_total),
        },
    ]

    ruptures = {0.0, longueur}
    ruptures.update(support["x"] for support in supports)
    ruptures.update(force["x"] for force in forces)
    ruptures.update(moment["x"] for moment in moments)
    for charge in reparties:
        ruptures.update((charge["start"], charge["end"]))
    ruptures = sorted(ruptures)
    points = {"N": [], "T": [], "M": []}
    intervalles = [
        equations_intervalle_appuis(a, b, forces, moments, reparties, reactions)
        for a, b in zip(ruptures[:-1], ruptures[1:]) if b > a
    ]
    for intervalle in intervalles:
        debut, fin = intervalle["from"], intervalle["to"]
        for index in range(31):
            x = debut + (fin - debut) * index / 30
            cote = "right" if index == 0 else "left" if index == 30 else "inside"
            n, t, m = valeurs_coupure_appuis(x, cote, forces, moments, reparties, reactions)
            for nom, valeur in (("N", n), ("T", t), ("M", m)):
                points[nom].append({"x": x, "value": valeur})

    maxima = maxima_diagrammes(intervalles)
    valeurs_appuis = valeurs_aux_appuis(supports, forces, moments, reparties, reactions)
    reactions_par_cote = {
        "left": next((r for r in reactions if r["id"] == "left"), {
            "id": "left", "x": 0.0, "type": "none", "rx": 0.0, "ry": 0.0, "moment": 0.0
        }),
        "right": next((r for r in reactions if r["id"] == "right"), {
            "id": "right", "x": longueur, "type": "none", "rx": 0.0, "ry": 0.0, "moment": 0.0
        }),
        "all": reactions,
    }
    return {
        "length": longueur,
        "beam_type": type_poutre,
        "analysis_available": True,
        "checks": checks_equilibre,
        "reactions": reactions_par_cote,
        "supports": supports,
        "support_values": valeurs_appuis,
        "maxima": maxima,
        "diagrams": points,
        "intervals": [
            {key: value for key, value in intervalle.items() if not key.startswith("_")}
            for intervalle in intervalles
        ],
        "sign_convention": (
            "x vers la droite, Fx vers la droite, Fy vers le haut, moments "
            "positifs dans le sens anti-horaire; N en traction, T positif vers "
            "le haut sur la partie gauche, M positif en flexion sagitante."
        ),
    }


def lire_positif(donnees, nom, autoriser_zero=False):
    valeur = lire_nombre(donnees, nom)
    if valeur < 0 or (valeur == 0 and not autoriser_zero):
        operateur = "positive ou nulle" if autoriser_zero else "strictement positive"
        raise ValueError("La valeur « {} » doit etre {}.".format(nom, operateur))
    return valeur


def resultat_composant(type_element, titre, modele, resultats, verifications=None, diagrammes=None):
    return {
        "type": type_element,
        "title": titre,
        "model": modele,
        "results": resultats,
        "checks": verifications or [],
        "diagrams": diagrammes or [],
    }


def analyser_poteau(parametres):
    hauteur = lire_positif(parametres, "height_m")
    facteur_longueur = lire_positif(parametres, "effective_length_factor")
    largeur = lire_positif(parametres, "width_mm") / 1000
    profondeur = lire_positif(parametres, "depth_mm") / 1000
    module = lire_positif(parametres, "E_GPa") * 1e9
    effort = lire_positif(parametres, "axial_load_kN")

    aire = largeur * profondeur
    inertie_min = min(
        largeur * profondeur ** 3 / 12,
        profondeur * largeur ** 3 / 12,
    )
    rayon_giration = math.sqrt(inertie_min / aire)
    longueur_eff = facteur_longueur * hauteur
    effort_critique = math.pi ** 2 * module * inertie_min / longueur_eff ** 2 / 1000
    contrainte = effort * 1000 / aire / 1e6
    taux = effort / effort_critique
    return resultat_composant(
        "column",
        "Calcul simplifie d'un poteau",
        "Poteau droit, section rectangulaire constante, charge axiale centree et flambement elastique d'Euler. Pas de flexion, imperfections ni verification de norme.",
        [
            {"label": "Aire de section", "value": aire * 1e4, "unit": "cm²", "formula": "A = b × h"},
            {"label": "Inertie minimale", "value": inertie_min * 1e8, "unit": "cm⁴", "formula": "Imin = min(bh³, hb³) / 12"},
            {"label": "Rayon de giration minimal", "value": rayon_giration * 1000, "unit": "mm", "formula": "imin = √(Imin / A)"},
            {"label": "Élancement", "value": longueur_eff / rayon_giration, "unit": "", "formula": "λ = K L / imin"},
            {"label": "Contrainte axiale moyenne", "value": contrainte, "unit": "MPa", "formula": "σ = N / A"},
            {"label": "Charge critique d'Euler", "value": effort_critique, "unit": "kN", "formula": "Ncr = π² E Imin / (K L)²"},
            {"label": "Rapport N / Ncr", "value": taux, "unit": "", "formula": "N / Ncr"},
        ],
        [{"label": "Stabilité élastique idéale (N < Ncr)", "passed": effort < effort_critique,
          "detail": "Comparaison indicative uniquement; elle ne remplace pas une vérification de résistance."}],
        [
        {
            "title": "Effort axial de compression",
            "kind": "line",
            "x_label": "Hauteur z (m)",
            "y_label": "N (kN)",
            "points": [{"x": 0, "y": effort}, {"x": hauteur, "y": effort}],
        },
        {
            "title": "Charge appliquée et charge critique d’Euler",
            "kind": "bar",
            "unit": "kN",
            "labels": ["N appliquée", "N critique"],
            "values": [effort, effort_critique],
        },
        ],
    )


def analyser_dalle(parametres):
    portee = lire_positif(parametres, "span_m")
    epaisseur = lire_positif(parametres, "thickness_mm") / 1000
    charge = lire_positif(parametres, "load_kPa", autoriser_zero=True)
    module = lire_positif(parametres, "E_GPa") * 1e9
    largeur_bande = 1.0
    charge_lineique = charge * largeur_bande
    inertie = largeur_bande * epaisseur ** 3 / 12
    moment = charge_lineique * portee ** 2 / 8
    tranchant = charge_lineique * portee / 2
    fleche = (
        5 * charge_lineique * 1000 * portee ** 4
        / (384 * module * inertie)
    )
    contrainte = moment * 1000 * epaisseur / 2 / inertie / 1e6
    points = []
    for index in range(21):
        x = portee * index / 20
        effort_tranchant_local = charge_lineique * (portee / 2 - x)
        moment_local = charge_lineique * x * (portee - x) / 2
        fleche_locale = (
            5 * charge_lineique * 1000 * portee ** 4
            / (384 * module * inertie)
            if x == portee / 2
            else charge_lineique * 1000 * x * (
                portee ** 3 - 2 * portee * x ** 2 + x ** 3
            ) / (24 * module * inertie)
        )
        points.append((x, effort_tranchant_local, moment_local, fleche_locale * 1000))

    return resultat_composant(
        "slab",
        "Calcul simplifie d'une dalle",
        "Bande de 1 m travaillant dans une direction, simplement appuyee, charge uniformement repartie. Beton elastique lineaire; poids propre a inclure dans la charge saisie.",
        [
            {"label": "Charge lineique sur la bande", "value": charge_lineique, "unit": "kN/m", "formula": "w = q × 1 m"},
            {"label": "Moment flechissant maximal", "value": moment, "unit": "kN·m/m", "formula": "Mmax = w L² / 8"},
            {"label": "Effort tranchant maximal", "value": tranchant, "unit": "kN/m", "formula": "Vmax = w L / 2"},
            {"label": "Contrainte de flexion elastique", "value": contrainte, "unit": "MPa", "formula": "σ = M (h/2) / I"},
            {"label": "Fleche au milieu", "value": fleche * 1000, "unit": "mm", "formula": "δmax = 5 w L⁴ / (384 E I)"},
            {"label": "Rapport portée / fleche", "value": portee / fleche if fleche else None, "unit": "", "formula": "L / δmax"},
        ],
        verifications=[{
            "label": "Equilibre vertical des reactions",
            "passed": math.isclose(2 * tranchant, charge_lineique * portee, rel_tol=1e-9, abs_tol=1e-9),
            "detail": "Les deux reactions d'appui compensent la charge uniformement repartie.",
        }],
        diagrammes=[
            {
                "title": "Effort tranchant de la bande",
                "kind": "line",
                "x_label": "Portée x (m)",
                "y_label": "V (kN/m)",
                "points": [{"x": x, "y": v} for x, v, _, _ in points],
            },
            {
                "title": "Moment fléchissant de la bande",
                "kind": "line",
                "x_label": "Portée x (m)",
                "y_label": "M (kN·m/m)",
                "points": [{"x": x, "y": m} for x, _, m, _ in points],
            },
            {
                "title": "Flèche élastique illustrative",
                "kind": "line",
                "x_label": "Portée x (m)",
                "y_label": "δ (mm)",
                "points": [{"x": x, "y": delta} for x, _, _, delta in points],
            },
        ],
    )


def analyser_semelle(parametres):
    largeur = lire_positif(parametres, "width_m")
    longueur = lire_positif(parametres, "length_m")
    effort = lire_positif(parametres, "axial_load_kN")
    moment_x = lire_nombre(parametres, "moment_x_kNm")
    moment_y = lire_nombre(parametres, "moment_y_kNm")
    contrainte_admissible = lire_positif(parametres, "allowable_pressure_kPa")

    excentricite_x = moment_y / effort
    excentricite_y = moment_x / effort
    pression_moyenne = effort / (largeur * longueur)
    pressions = [
        pression_moyenne * (1 + sx * 6 * excentricite_x / largeur + sy * 6 * excentricite_y / longueur)
        for sx in (-1, 1)
        for sy in (-1, 1)
    ]
    pression_min = min(pressions)
    pression_max = max(pressions)
    contact_complet = pression_min >= 0
    portance_ok = pression_max <= contrainte_admissible
    return resultat_composant(
        "footing",
        "Calcul simplifie d'une semelle",
        "Semelle rigide rectangulaire sur sol lineaire, pressions de contact lineaires sous N, Mx et My. Sans poids propre, renforcement, poinconnement, glissement ni reglementation geotechnique.",
        [
            {"label": "Excentricite selon B", "value": excentricite_x, "unit": "m", "formula": "eB = My / N"},
            {"label": "Excentricite selon L", "value": excentricite_y, "unit": "m", "formula": "eL = Mx / N"},
            {"label": "Pression moyenne", "value": pression_moyenne, "unit": "kPa", "formula": "q0 = N / (B L)"},
            {"label": "Pression minimale aux angles", "value": pression_min, "unit": "kPa", "formula": "q = q0 (1 ± 6eB/B ± 6eL/L)"},
            {"label": "Pression maximale aux angles", "value": pression_max, "unit": "kPa", "formula": "q = q0 (1 ± 6eB/B ± 6eL/L)"},
            {"label": "Taux de pression admissible", "value": pression_max / contrainte_admissible, "unit": "", "formula": "qmax / qadmissible"},
        ],
        [
            {"label": "Contact complet (qmin ≥ 0)", "passed": contact_complet,
             "detail": "Une pression minimale negative indique un decollement; le modele lineaire de pleine assise n'est alors plus valable."},
            {"label": "Pression maximale ≤ pression admissible", "passed": portance_ok,
             "detail": "Comparer a une valeur geotechnique adaptee au site."},
        ],
        [
            {
                "title": "Pression linéaire aux quatre angles",
                "kind": "bar",
                "unit": "kPa",
                "labels": ["Angle 1", "Angle 2", "Angle 3", "Angle 4"],
                "values": pressions,
            },
        ],
    )


def transposer_matrice(matrice):
    return [list(colonne) for colonne in zip(*matrice)]


def multiplier_matrices(gauche, droite):
    transposee_droite = transposer_matrice(droite)
    return [
        [sum(a * b for a, b in zip(ligne, colonne)) for colonne in transposee_droite]
        for ligne in gauche
    ]


def matrice_rigidite_portique(longueur, cosinus, sinus, module, aire, inertie):
    ea = module * aire
    ei = module * inertie
    k_local = [
        [ea / longueur, 0, 0, -ea / longueur, 0, 0],
        [0, 12 * ei / longueur ** 3, 6 * ei / longueur ** 2, 0, -12 * ei / longueur ** 3, 6 * ei / longueur ** 2],
        [0, 6 * ei / longueur ** 2, 4 * ei / longueur, 0, -6 * ei / longueur ** 2, 2 * ei / longueur],
        [-ea / longueur, 0, 0, ea / longueur, 0, 0],
        [0, -12 * ei / longueur ** 3, -6 * ei / longueur ** 2, 0, 12 * ei / longueur ** 3, -6 * ei / longueur ** 2],
        [0, 6 * ei / longueur ** 2, 2 * ei / longueur, 0, -6 * ei / longueur ** 2, 4 * ei / longueur],
    ]
    transformation = [
        [cosinus, sinus, 0, 0, 0, 0],
        [-sinus, cosinus, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, 0, 0, cosinus, sinus, 0],
        [0, 0, 0, -sinus, cosinus, 0],
        [0, 0, 0, 0, 0, 1],
    ]
    k_global = multiplier_matrices(
        transposer_matrice(transformation),
        multiplier_matrices(k_local, transformation),
    )
    return k_local, transformation, k_global


def analyser_portique(parametres):
    portee = lire_positif(parametres, "bay_width_m")
    hauteur = lire_positif(parametres, "story_height_m")
    largeur_poteau = lire_positif(parametres, "column_width_mm") / 1000
    profondeur_poteau = lire_positif(parametres, "column_depth_mm") / 1000
    largeur_poutre = lire_positif(parametres, "beam_width_mm") / 1000
    profondeur_poutre = lire_positif(parametres, "beam_depth_mm") / 1000
    module = lire_positif(parametres, "E_GPa") * 1e9
    effort_horizontal = lire_positif(parametres, "horizontal_load_kN", autoriser_zero=True) * 1000
    charge_poutre = lire_positif(parametres, "beam_load_kN_m", autoriser_zero=True) * 1000

    noeuds = [(0.0, 0.0), (0.0, hauteur), (portee, hauteur), (portee, 0.0)]
    elements = [
        (0, 1, largeur_poteau * profondeur_poteau, largeur_poteau * profondeur_poteau ** 3 / 12, False),
        (1, 2, largeur_poutre * profondeur_poutre, largeur_poutre * profondeur_poutre ** 3 / 12, True),
        (3, 2, largeur_poteau * profondeur_poteau, largeur_poteau * profondeur_poteau ** 3 / 12, False),
    ]
    degres_libres_totaux = 3 * len(noeuds)
    matrice = [[0.0] * degres_libres_totaux for _ in range(degres_libres_totaux)]
    charges = [0.0] * degres_libres_totaux
    elements_prepares = []

    for debut, fin, aire, inertie, charge_uniforme in elements:
        x0, y0 = noeuds[debut]
        x1, y1 = noeuds[fin]
        dx, dy = x1 - x0, y1 - y0
        longueur = math.hypot(dx, dy)
        cosinus, sinus = dx / longueur, dy / longueur
        k_local, transformation, k_global = matrice_rigidite_portique(
            longueur, cosinus, sinus, module, aire, inertie
        )
        dofs = [3 * debut + i for i in range(3)] + [3 * fin + i for i in range(3)]
        for i, dof_i in enumerate(dofs):
            for j, dof_j in enumerate(dofs):
                matrice[dof_i][dof_j] += k_global[i][j]
        charge_locale = [0.0] * 6
        if charge_uniforme:
            charge_locale = [
                0.0, -charge_poutre * longueur / 2, -charge_poutre * longueur ** 2 / 12,
                0.0, -charge_poutre * longueur / 2, charge_poutre * longueur ** 2 / 12,
            ]
        charge_globale = [
            sum(transformation[j][i] * charge_locale[j] for j in range(6))
            for i in range(6)
        ]
        for i, dof in enumerate(dofs):
            charges[dof] += charge_globale[i]
        elements_prepares.append((dofs, k_local, transformation, charge_locale))

    charges[3 * 2] += effort_horizontal
    bloques = set(range(3)) | set(range(9, 12))
    livres = [i for i in range(degres_libres_totaux) if i not in bloques]
    reduite = [[matrice[i][j] for j in livres] for i in livres]
    deplacements_libres = resoudre_systeme(reduite, [charges[i] for i in livres])
    deplacements = [0.0] * degres_libres_totaux
    for i, valeur in zip(livres, deplacements_libres):
        deplacements[i] = valeur
    residus = [
        sum(matrice[i][j] * deplacements[j] for j in range(degres_libres_totaux)) - charges[i]
        for i in range(degres_libres_totaux)
    ]

    moments_extremes = []
    moments_extremites = []
    for dofs, k_local, transformation, charge_locale in elements_prepares:
        deplacements_globaux = [deplacements[i] for i in dofs]
        deplacements_locaux = [
            sum(transformation[i][j] * deplacements_globaux[j] for j in range(6))
            for i in range(6)
        ]
        efforts_locaux = [
            sum(k_local[i][j] * deplacements_locaux[j] for j in range(6)) - charge_locale[i]
            for i in range(6)
        ]
        moments_extremes.extend((abs(efforts_locaux[2]), abs(efforts_locaux[5])))
        moments_extremites.extend((efforts_locaux[2] / 1000, efforts_locaux[5] / 1000))

    reaction_gauche = residus[:3]
    reaction_droite = residus[9:12]
    residu_horizontal = reaction_gauche[0] + reaction_droite[0] + effort_horizontal
    residu_vertical = reaction_gauche[1] + reaction_droite[1] - charge_poutre * portee
    residu_moment = (
        reaction_gauche[2] + reaction_droite[2]
        + portee * reaction_droite[1]
        - effort_horizontal * hauteur
        - charge_poutre * portee ** 2 / 2
    )
    verifications = [
        {
            "label": "Equilibre horizontal global",
            "passed": abs(residu_horizontal) <= 1e-7 * max(1.0, effort_horizontal + abs(reaction_gauche[0]) + abs(reaction_droite[0])),
            "detail": "Somme des forces horizontales : {:.6g} N.".format(residu_horizontal),
        },
        {
            "label": "Equilibre vertical global",
            "passed": abs(residu_vertical) <= 1e-7 * max(1.0, charge_poutre * portee + abs(reaction_gauche[1]) + abs(reaction_droite[1])),
            "detail": "Somme des forces verticales : {:.6g} N.".format(residu_vertical),
        },
        {
            "label": "Equilibre global des moments",
            "passed": abs(residu_moment) <= 1e-7 * max(1.0, abs(reaction_gauche[2]) + abs(reaction_droite[2]) + abs(portee * reaction_droite[1]) + effort_horizontal * hauteur + charge_poutre * portee ** 2 / 2),
            "detail": "Somme des moments a la base gauche : {:.6g} N.m.".format(residu_moment),
        },
    ]
    return resultat_composant(
        "frame",
        "Calcul simplifie d'un portique",
        "Portique plan a un niveau et une travee, assemblages rigides, pieds encastres, elements elastiques lineaires. Effort horizontal au noeud haut droit et charge uniformement repartie sur la poutre; pas d'effets du second ordre ni de verification normative.",
        [
            {"label": "Deplacement horizontal maximal en tete", "value": max(abs(deplacements[3]), abs(deplacements[6])) * 1000, "unit": "mm", "formula": "Resolution matricielle K u = F"},
            {"label": "Rotation en tete droite", "value": deplacements[8], "unit": "rad", "formula": "Rotation nodale issue du modele de portique"},
            {"label": "Moment d'encastrement gauche", "value": reaction_gauche[2] / 1000, "unit": "kN·m", "formula": "Reaction obtenue par K u − F"},
            {"label": "Moment d'encastrement droit", "value": reaction_droite[2] / 1000, "unit": "kN·m", "formula": "Reaction obtenue par K u − F"},
            {"label": "Moment maximal aux extremites des elements", "value": max(moments_extremes) / 1000, "unit": "kN·m", "formula": "Efforts d'extremite des elements"},
            {"label": "Reaction horizontale totale", "value": (reaction_gauche[0] + reaction_droite[0]) / 1000, "unit": "kN", "formula": "Σ Rx aux pieds"},
            {"label": "Reaction verticale totale", "value": (reaction_gauche[1] + reaction_droite[1]) / 1000, "unit": "kN", "formula": "Σ Ry aux pieds"},
        ],
        verifications=verifications,
        diagrammes=[
            {
                "title": "Moments fléchissants aux extrémités des barres",
                "kind": "bar",
                "unit": "kN·m",
                "labels": [
                    "Poteau gauche · pied", "Poteau gauche · tête",
                    "Poutre · gauche", "Poutre · droite",
                    "Poteau droit · pied", "Poteau droit · tête",
                ],
                "values": moments_extremites,
            },
        ],
    )


def analyser_voile(parametres):
    hauteur = lire_positif(parametres, "height_m")
    longueur = lire_positif(parametres, "length_m")
    epaisseur = lire_positif(parametres, "thickness_mm") / 1000
    module = lire_positif(parametres, "E_GPa") * 1e9
    pression = lire_positif(parametres, "lateral_pressure_kPa", autoriser_zero=True)
    force_tete = lire_positif(parametres, "top_force_kN", autoriser_zero=True)
    inertie = epaisseur * longueur ** 3 / 12
    module_section = epaisseur * longueur ** 2 / 6
    charge_lineique = pression * longueur
    effort_tranchant = force_tete + charge_lineique * hauteur
    moment = force_tete * hauteur + charge_lineique * hauteur ** 2 / 2
    fleche = (
        force_tete * 1000 * hauteur ** 3 / (3 * module * inertie)
        + charge_lineique * 1000 * hauteur ** 4 / (8 * module * inertie)
    )
    contrainte = moment * 1000 / module_section / 1e6
    points = []
    for index in range(21):
        z = hauteur * index / 20
        hauteur_restante = hauteur - z
        cisaillement_local = force_tete + charge_lineique * hauteur_restante
        moment_local = force_tete * hauteur_restante + charge_lineique * hauteur_restante ** 2 / 2
        deplacement_local = (
            force_tete * 1000 * z ** 2 * (3 * hauteur - z) / (6 * module * inertie)
            + charge_lineique * 1000 * z ** 2
            * (6 * hauteur ** 2 - 4 * hauteur * z + z ** 2)
            / (24 * module * inertie)
        )
        points.append((z, cisaillement_local, moment_local, deplacement_local * 1000))

    return resultat_composant(
        "wall",
        "Calcul simplifie d'un voile",
        "Voile en console encastree a la base, section rectangulaire constante, charge laterale uniforme et effort en tete. Analyse elastique lineaire sans fissuration, ferraillage ni norme.",
        [
            {"label": "Effort tranchant a la base", "value": effort_tranchant, "unit": "kN", "formula": "V = H + p L h"},
            {"label": "Moment a la base", "value": moment, "unit": "kN·m", "formula": "M = H h + p L h² / 2"},
            {"label": "Contrainte elastique maximale", "value": contrainte, "unit": "MPa", "formula": "σ = M / W"},
            {"label": "Deplacement en tete", "value": fleche * 1000, "unit": "mm", "formula": "δ = H h³/(3EI) + w h⁴/(8EI)"},
            {"label": "Inertie dans le plan", "value": inertie * 1e8, "unit": "cm⁴", "formula": "I = t L³ / 12"},
        ],
        verifications=[{
            "label": "Equilibre des efforts lateraux",
            "passed": math.isclose(effort_tranchant, force_tete + charge_lineique * hauteur, rel_tol=1e-9, abs_tol=1e-9),
            "detail": "L'effort tranchant a la base reprend la force en tete et la pression repartie.",
        }],
        diagrammes=[
            {
                "title": "Effort tranchant le long du voile",
                "kind": "line",
                "x_label": "Hauteur z (m)",
                "y_label": "V (kN)",
                "points": [{"x": z, "y": v} for z, v, _, _ in points],
            },
            {
                "title": "Moment fléchissant le long du voile",
                "kind": "line",
                "x_label": "Hauteur z (m)",
                "y_label": "M (kN·m)",
                "points": [{"x": z, "y": m} for z, _, m, _ in points],
            },
            {
                "title": "Déplacement latéral élastique",
                "kind": "line",
                "x_label": "Hauteur z (m)",
                "y_label": "δ (mm)",
                "points": [{"x": z, "y": delta} for z, _, _, delta in points],
            },
        ],
    )


def analyser_contreventement(parametres):
    largeur = lire_positif(parametres, "bay_width_m")
    hauteur = lire_positif(parametres, "story_height_m")
    aire = lire_positif(parametres, "brace_area_mm2") * 1e-6
    module = lire_positif(parametres, "E_GPa") * 1e9
    effort_horizontal = lire_positif(parametres, "horizontal_load_kN", autoriser_zero=True)
    longueur = math.hypot(largeur, hauteur)
    cosinus = largeur / longueur
    effort_barre = effort_horizontal / cosinus
    contrainte = effort_barre * 1000 / aire / 1e6
    allongement = effort_barre * 1000 * longueur / (module * aire)
    derive = allongement / cosinus
    return resultat_composant(
        "bracing",
        "Calcul simplifie d'un contreventement",
        "Une diagonale unique reprend le cisaillement horizontal par traction axiale. Noeuds articules et comportement elastique; pas de flambement en compression, assemblages ni verification de norme.",
        [
            {"label": "Longueur de la diagonale", "value": longueur, "unit": "m", "formula": "L = √(B² + h²)"},
            {"label": "Effort axial dans la diagonale", "value": effort_barre, "unit": "kN", "formula": "N = V / cos(θ)"},
            {"label": "Contrainte axiale", "value": contrainte, "unit": "MPa", "formula": "σ = N / A"},
            {"label": "Allongement de la diagonale", "value": allongement * 1000, "unit": "mm", "formula": "ΔL = N L / (E A)"},
            {"label": "Deplacement horizontal estime", "value": derive * 1000, "unit": "mm", "formula": "δ = ΔL / cos(θ)"},
        ],
        verifications=[{
            "label": "Equilibre horizontal de la diagonale",
            "passed": math.isclose(effort_barre * cosinus, effort_horizontal, rel_tol=1e-9, abs_tol=1e-9),
            "detail": "La composante horizontale de l'effort axial reprend le cisaillement applique.",
        }],
        diagrammes=[
            {
                "title": "Effort axial dans la diagonale tendue",
                "kind": "line",
                "x_label": "Position le long de la diagonale (m)",
                "y_label": "N (kN)",
                "points": [{"x": 0, "y": effort_barre}, {"x": longueur, "y": effort_barre}],
            },
            {
                "title": "Déplacement horizontal estimé par étage",
                "kind": "line",
                "x_label": "Hauteur z (m)",
                "y_label": "δ (mm)",
                "points": [
                    {"x": 0, "y": 0},
                    {"x": hauteur, "y": derive * 1000},
                ],
            },
        ],
    )


def analyser_soutenement(parametres):
    hauteur = lire_positif(parametres, "height_m")
    poids_volumique = lire_positif(parametres, "soil_unit_weight_kN_m3")
    angle = lire_nombre(parametres, "friction_angle_deg")
    surcharge = lire_positif(parametres, "surcharge_kPa", autoriser_zero=True)
    largeur = lire_positif(parametres, "base_width_m")
    poids = lire_positif(parametres, "wall_weight_kN_m")
    bras = lire_positif(parametres, "weight_lever_arm_m")
    frottement = lire_positif(parametres, "base_friction_coefficient", autoriser_zero=True)
    if not 0 <= angle < 90:
        raise ValueError("L'angle de frottement doit etre compris entre 0 et 90 degres.")
    if bras >= largeur:
        raise ValueError("Le bras de levier du poids doit etre inferieur a la largeur de base.")

    coefficient = math.tan(math.radians(45 - angle / 2)) ** 2
    poussee = coefficient * (poids_volumique * hauteur ** 2 / 2 + surcharge * hauteur)
    moment_renversement = coefficient * (
        poids_volumique * hauteur ** 3 / 6 + surcharge * hauteur ** 2 / 2
    )
    moment_stabilisant = poids * bras
    facteur_renversement = moment_stabilisant / moment_renversement if moment_renversement else None
    facteur_glissement = frottement * poids / poussee if poussee else None
    position_resultante = bras - moment_renversement / poids
    excentricite = position_resultante - largeur / 2
    pression_moyenne = poids / largeur
    pression_max = pression_moyenne * (1 + 6 * abs(excentricite) / largeur)
    pression_min = pression_moyenne * (1 - 6 * abs(excentricite) / largeur)
    contact_complet = abs(excentricite) <= largeur / 6
    points_poussee = [
        {
            "x": hauteur * index / 20,
            "y": coefficient * (
                poids_volumique * hauteur * index / 20 + surcharge
            ),
        }
        for index in range(21)
    ]

    return resultat_composant(
        "retaining",
        "Calcul simplifie d'un mur de soutenement",
        "Mur poids par metre de longueur, remblai horizontal, poussee active de Rankine, sans nappe, cohesion ni butee. Les facteurs calcules sont indicatifs et ne sont pas des criteres reglementaires.",
        [
            {"label": "Coefficient de poussee active Ka", "value": coefficient, "unit": "", "formula": "Ka = tan²(45° − φ/2)"},
            {"label": "Poussee horizontale totale", "value": poussee, "unit": "kN/m", "formula": "P = Ka (γ h²/2 + q h)"},
            {"label": "Moment de renversement au pied", "value": moment_renversement, "unit": "kN·m/m", "formula": "Mot = Ka (γ h³/6 + q h²/2)"},
            {"label": "Facteur de securite au renversement", "value": facteur_renversement, "unit": "", "formula": "FS = W x / Mot"},
            {"label": "Facteur de securite au glissement", "value": facteur_glissement, "unit": "", "formula": "FS = μ W / P"},
            {"label": "Excentricite de la resultante", "value": excentricite, "unit": "m", "formula": "e = xresultante − B / 2"},
            {"label": "Pression maximale sous base", "value": pression_max, "unit": "kPa", "formula": "qmax = W/B (1 + 6|e|/B)"},
            {"label": "Pression minimale sous base", "value": pression_min, "unit": "kPa", "formula": "qmin = W/B (1 − 6|e|/B)"},
        ],
        [{"label": "Resultante dans le tiers central de la base", "passed": contact_complet,
          "detail": "Si cette condition echoue, la formule lineaire indique une zone en traction; une analyse de contact partiel est necessaire."}],
        [
            {
                "title": "Pression latérale active du remblai",
                "kind": "line",
                "x_label": "Profondeur z depuis le terrain (m)",
                "y_label": "p (kPa)",
                "points": points_poussee,
            },
            {
                "title": "Pressions indicatives sous la base",
                "kind": "bar",
                "unit": "kPa",
                "labels": ["q minimale", "q maximale"],
                "values": [pression_min, pression_max],
            },
        ],
    )


def analyser_composant(donnees):
    if not isinstance(donnees, dict):
        raise ValueError("La requete doit contenir un objet JSON.")
    type_element = donnees.get("type")
    parametres = donnees.get("parameters")
    if not isinstance(parametres, dict):
        raise ValueError("Les parametres du calcul sont invalides.")
    calculateurs = {
        "column": analyser_poteau,
        "slab": analyser_dalle,
        "footing": analyser_semelle,
        "frame": analyser_portique,
        "wall": analyser_voile,
        "bracing": analyser_contreventement,
        "retaining": analyser_soutenement,
    }
    if not isinstance(type_element, str) or type_element not in calculateurs:
        raise ValueError("Type d'element inconnu.")
    return calculateurs[type_element](parametres)


# Page du formulaire.
@app.get("/")
def accueil():
    return render_template("index.html")


# Point d'entree utilise par la page pour lancer l'analyse.
@app.post("/api/analyze")
def api_analyser():
    donnees = request.get_json(silent=True)
    if not isinstance(donnees, dict):
        return jsonify({"error": "Requete JSON invalide."}), 400
    try:
        resultat = analyser(donnees)
    except ValueError as erreur:
        return jsonify({"error": str(erreur)}), 400
    return jsonify(resultat)


@app.post("/api/component-analyze")
def api_analyser_composant():
    donnees = request.get_json(silent=True)
    if not isinstance(donnees, dict):
        return jsonify({"error": "Requete JSON invalide."}), 400
    try:
        resultat = analyser_composant(donnees)
    except ValueError as erreur:
        return jsonify({"error": str(erreur)}), 400
    return jsonify(resultat)


# Demarre le serveur de developpement lorsqu'on lance directement ce fichier.
if __name__ == "__main__":
    app.run(debug=True)
