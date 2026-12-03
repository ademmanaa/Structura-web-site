import math
import unittest

from app import analyser, analyser_composant, app


# Verifie quelques poutres de reference et les messages des cas non calculables.
class CalculPoutreTests(unittest.TestCase):
    def setUp(self):
        self.client = app.test_client()

    def test_force_ponctuelle_au_centre(self):
        donnees = {
            "length": 6,
            "supports": {"left": "pin", "right": "simple"},
            "loads": [{"type": "force", "x": 3, "fx": 0, "fy": -1000}],
        }

        response = self.client.post("/api/analyze", json=donnees)
        resultat = response.get_json()

        self.assertEqual(response.status_code, 200)
        self.assertEqual(resultat["beam_type"], "isostatique")
        self.assertAlmostEqual(resultat["reactions"]["left"]["ry"], 500)
        self.assertAlmostEqual(resultat["reactions"]["right"]["ry"], 500)
        self.assertAlmostEqual(resultat["maxima"]["M"]["x"], 3)
        self.assertAlmostEqual(resultat["maxima"]["M"]["value"], 1500)
        self.assertAlmostEqual(abs(resultat["maxima"]["T"]["value"]), 500)
        self.assertEqual([support["x"] for support in resultat["support_values"]], [0, 6])
        self.assertAlmostEqual(
            max(point["value"] for point in resultat["diagrams"]["M"]),
            1500,
        )
        self.assertEqual(resultat["intervals"][0]["N"], "0")

    def test_charge_repartie_lineaire(self):
        resultat = analyser({
            "length": 6,
            "supports": {"left": "pin", "right": "simple"},
            "loads": [{
                "type": "distributed",
                "start": 0,
                "end": 6,
                "q_start": 0,
                "q_end": -1000,
            }],
        })

        self.assertAlmostEqual(resultat["reactions"]["left"]["ry"], 1000)
        self.assertAlmostEqual(resultat["reactions"]["right"]["ry"], 2000)
        self.assertAlmostEqual(resultat["diagrams"]["M"][-1]["value"], 0)
        self.assertEqual(len(resultat["intervals"]), 1)

    def test_force_horizontale_et_equilibre(self):
        resultat = analyser({
            "length": 4,
            "supports": {"left": "pin", "right": "simple"},
            "loads": [{"type": "force", "x": 2, "fx": 250, "fy": 0}],
        })

        self.assertAlmostEqual(resultat["reactions"]["left"]["rx"], -250)
        self.assertAlmostEqual(abs(resultat["maxima"]["N"]["value"]), 250)
        self.assertAlmostEqual(resultat["support_values"][0]["N_right"], -250)
        self.assertTrue(all(
            math.isclose(point["value"], 0, abs_tol=1e-9)
            for point in resultat["diagrams"]["N"][-30:]
        ))

    def test_moment_ponctuel_cree_un_saut_dans_M(self):
        resultat = analyser({
            "length": 4,
            "supports": {"left": "pin", "right": "simple"},
            "loads": [{"type": "moment", "x": 2, "moment": 100}],
        })
        valeurs_au_point = [
            point["value"]
            for point in resultat["diagrams"]["M"]
            if math.isclose(point["x"], 2)
        ]

        self.assertEqual(len(valeurs_au_point), 2)
        self.assertAlmostEqual(valeurs_au_point[0], 50)
        self.assertAlmostEqual(valeurs_au_point[1], -50)

    def test_poutre_hyperstatique_est_resolue(self):
        response = self.client.post("/api/analyze", json={
            "length": 6,
            "supports": {"left": "fixed", "right": "fixed"},
            "loads": [{
                "type": "distributed",
                "start": 0,
                "end": 6,
                "q_start": -1000,
                "q_end": -1000,
            }],
        })
        resultat = response.get_json()

        self.assertEqual(response.status_code, 200)
        self.assertEqual(resultat["beam_type"], "hyperstatique")
        self.assertTrue(resultat["analysis_available"])
        self.assertAlmostEqual(resultat["reactions"]["left"]["ry"], 3000)
        self.assertAlmostEqual(resultat["reactions"]["right"]["ry"], 3000)
        self.assertAlmostEqual(resultat["maxima"]["M"]["value"], -3000)

    def test_poutre_hypostatique_est_signalee(self):
        resultat = analyser({
            "length": 6,
            "supports": {"left": "simple", "right": "none"},
            "loads": [],
        })

        self.assertEqual(resultat["beam_type"], "hypostatique")
        self.assertFalse(resultat["analysis_available"])
        self.assertIn("instable", resultat["warning"])

    def test_appui_intermediaire_et_extremum_exact(self):
        resultat = analyser({
            "length": 6,
            "supports": {"left": "pin", "right": "simple"},
            "intermediate_supports": [{"x": 3, "type": "simple"}],
            "loads": [{"type": "force", "x": 1.3, "fx": 0, "fy": -1000}],
        })

        self.assertEqual(resultat["beam_type"], "hyperstatique")
        self.assertEqual(len(resultat["reactions"]["all"]), 3)
        self.assertAlmostEqual(
            sum(reaction["ry"] for reaction in resultat["reactions"]["all"]),
            1000,
        )
        self.assertAlmostEqual(resultat["maxima"]["M"]["x"], 1.3)
        self.assertAlmostEqual(
            abs(resultat["maxima"]["M"]["value"]),
            abs(resultat["reactions"]["left"]["ry"] * 1.3),
        )

    def test_page_web_disponible(self):
        response = self.client.get("/")
        self.assertEqual(response.status_code, 200)
        page = response.get_data(as_text=True)
        self.assertNotIn("Module d'Young", page)
        self.assertNotIn('id="area"', page)
        self.assertNotIn('id="inertia"', page)


class CalculComposantsTests(unittest.TestCase):
    def analyser_type(self, type_element, parametres):
        return analyser_composant({"type": type_element, "parameters": parametres})

    def test_poteau_et_flambement_d_euler(self):
        resultat = self.analyser_type("column", {
            "height_m": 3, "effective_length_factor": 1,
            "width_mm": 300, "depth_mm": 400, "E_GPa": 30,
            "axial_load_kN": 500,
        })

        valeurs = {item["label"]: item["value"] for item in resultat["results"]}
        self.assertAlmostEqual(valeurs["Aire de section"], 1200)
        self.assertAlmostEqual(valeurs["Charge critique d'Euler"], math.pi ** 2 * 30e9 * 0.0009 / 9 / 1000)
        self.assertTrue(resultat["checks"][0]["passed"])
        self.assertEqual(len(resultat["diagrams"]), 2)
        self.assertEqual([point["y"] for point in resultat["diagrams"][0]["points"]], [500, 500])
        self.assertEqual(resultat["diagrams"][1]["values"][0], 500)

    def test_dalle_et_semelle(self):
        dalle = self.analyser_type("slab", {
            "span_m": 4, "thickness_mm": 200, "load_kPa": 5, "E_GPa": 30,
        })
        valeurs_dalle = {item["label"]: item["value"] for item in dalle["results"]}
        self.assertAlmostEqual(valeurs_dalle["Moment flechissant maximal"], 10)
        self.assertAlmostEqual(valeurs_dalle["Effort tranchant maximal"], 10)
        diagramme_moment = next(diagram for diagram in dalle["diagrams"] if diagram["y_label"].startswith("M "))
        self.assertAlmostEqual(max(point["y"] for point in diagramme_moment["points"]), valeurs_dalle["Moment flechissant maximal"])
        diagramme_fleche = next(diagram for diagram in dalle["diagrams"] if diagram["y_label"].startswith("δ "))
        self.assertAlmostEqual(max(point["y"] for point in diagramme_fleche["points"]), valeurs_dalle["Fleche au milieu"])

        semelle = self.analyser_type("footing", {
            "width_m": 2, "length_m": 2, "axial_load_kN": 400,
            "moment_x_kNm": 0, "moment_y_kNm": 20,
            "allowable_pressure_kPa": 200,
        })
        valeurs_semelle = {item["label"]: item["value"] for item in semelle["results"]}
        self.assertAlmostEqual(valeurs_semelle["Pression minimale aux angles"], 85)
        self.assertAlmostEqual(valeurs_semelle["Pression maximale aux angles"], 115)
        self.assertTrue(all(check["passed"] for check in semelle["checks"]))
        self.assertAlmostEqual(min(semelle["diagrams"][0]["values"]), valeurs_semelle["Pression minimale aux angles"])
        self.assertAlmostEqual(max(semelle["diagrams"][0]["values"]), valeurs_semelle["Pression maximale aux angles"])

    def test_portique_equilibre_sous_charges(self):
        resultat = self.analyser_type("frame", {
            "bay_width_m": 5, "story_height_m": 3,
            "column_width_mm": 300, "column_depth_mm": 400,
            "beam_width_mm": 300, "beam_depth_mm": 500,
            "E_GPa": 30, "horizontal_load_kN": 10, "beam_load_kN_m": 10,
        })
        valeurs = {item["label"]: item["value"] for item in resultat["results"]}

        self.assertGreater(valeurs["Deplacement horizontal maximal en tete"], 0)
        self.assertAlmostEqual(valeurs["Reaction horizontale totale"], -10, places=6)
        self.assertAlmostEqual(valeurs["Reaction verticale totale"], 50, places=6)
        self.assertEqual(len(resultat["diagrams"][0]["values"]), 6)

    def test_voile_contreventement_et_soutenement(self):
        voile = self.analyser_type("wall", {
            "height_m": 3, "length_m": 3, "thickness_mm": 200,
            "E_GPa": 30, "lateral_pressure_kPa": 10, "top_force_kN": 0,
        })
        valeurs_voile = {item["label"]: item["value"] for item in voile["results"]}
        self.assertAlmostEqual(valeurs_voile["Effort tranchant a la base"], 90)
        self.assertAlmostEqual(valeurs_voile["Moment a la base"], 135)
        self.assertAlmostEqual(voile["diagrams"][0]["points"][0]["y"], valeurs_voile["Effort tranchant a la base"])
        self.assertAlmostEqual(voile["diagrams"][1]["points"][0]["y"], valeurs_voile["Moment a la base"])
        self.assertAlmostEqual(voile["diagrams"][2]["points"][-1]["y"], valeurs_voile["Deplacement en tete"])

        contreventement = self.analyser_type("bracing", {
            "bay_width_m": 4, "story_height_m": 3,
            "brace_area_mm2": 2000, "E_GPa": 200, "horizontal_load_kN": 20,
        })
        valeurs_contreventement = {item["label"]: item["value"] for item in contreventement["results"]}
        self.assertAlmostEqual(valeurs_contreventement["Effort axial dans la diagonale"], 25)
        self.assertAlmostEqual(valeurs_contreventement["Contrainte axiale"], 12.5)
        self.assertEqual([point["y"] for point in contreventement["diagrams"][0]["points"]], [25, 25])

        soutenement = self.analyser_type("retaining", {
            "height_m": 3, "soil_unit_weight_kN_m3": 18,
            "friction_angle_deg": 30, "surcharge_kPa": 0,
            "base_width_m": 3, "wall_weight_kN_m": 150,
            "weight_lever_arm_m": 1.5, "base_friction_coefficient": 0.5,
        })
        valeurs_soutenement = {item["label"]: item["value"] for item in soutenement["results"]}
        self.assertAlmostEqual(valeurs_soutenement["Poussee horizontale totale"], 27)
        self.assertTrue(soutenement["checks"][0]["passed"])
        self.assertAlmostEqual(soutenement["diagrams"][0]["points"][-1]["y"], 18)

    def test_charge_nulle_retourne_un_resultat_json_valide(self):
        response = app.test_client().post("/api/component-analyze", json={
            "type": "slab",
            "parameters": {
                "span_m": 4, "thickness_mm": 200, "load_kPa": 0, "E_GPa": 30,
            },
        })

        self.assertEqual(response.status_code, 200)
        resultat = response.get_json()
        rapport = next(item for item in resultat["results"] if item["label"] == "Rapport portée / fleche")
        self.assertIsNone(rapport["value"])

    def test_api_refuse_les_donnees_invalides(self):
        client = app.test_client()
        response = client.post("/api/component-analyze", json={"type": "unknown", "parameters": {}})

        self.assertEqual(response.status_code, 400)
        self.assertIn("inconnu", response.get_json()["error"])
        response = client.post("/api/component-analyze", json={"type": [], "parameters": {}})
        self.assertEqual(response.status_code, 400)
        response = client.post("/api/component-analyze", json={
            "type": "column", "parameters": {"height_m": 0},
        })
        self.assertEqual(response.status_code, 400)
        self.assertIn("positive", response.get_json()["error"])


if __name__ == "__main__":
    unittest.main()
