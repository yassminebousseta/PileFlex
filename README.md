# PileFlex — Application web

Application Streamlit tirée du notebook `Programme_pile_semelle V07_12 Final.ipynb` :
étude élastique FHWA d'une pile de pont sur semelle et vérifications simplifiées selon Mohr–Coulomb.

## 1. Prérequis
- Windows 10/11, macOS ou Linux
- Python 3.10 ou plus récent
- Connexion Internet lors de la première installation des bibliothèques

## 2. Démarrage rapide sous Windows
1. Décompresser `PileFlex.zip` dans un dossier.
2. Double-cliquer sur `Lancer_PileFlex_Windows.bat`.
   Au premier lancement, il crée un environnement Python (`.venv`) et installe les bibliothèques.
3. Le navigateur s'ouvre sur `http://localhost:8501`.

## 3. Installation manuelle (Windows)
Dans le dossier `PileFlex`, ouvrir une invite de commandes (taper `cmd` dans la barre d'adresse de l'explorateur), puis :
```bash
py -m venv .venv
.venv\Scripts\activate
python -m pip install --upgrade pip
pip install -r requirements.txt
streamlit run app.py
```

## 4. Installation macOS / Linux
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

## 5. Utilisation
- Saisir les dimensions, matériaux, charges et paramètres du sol dans le panneau latéral.
- Cliquer sur **Lancer les calculs**. Si une donnée est modifiée sans relancer, un bandeau le signale :
  les résultats et les exports correspondent toujours au dernier calcul lancé.
- Onglets :
  - **Vue générale** : efforts, caractéristiques pile/semelle, composition des masses, données utilisées.
  - **Calcul élastique** : facteurs d'encastrement (fig. 9-6) et rigidités FHWA (fig. 9-5),
    déplacements, rotation, tassements et période propre, puis effet du second ordre P-Delta
    (moments, rotations et déplacements au 2e ordre), avec les figures associées.
  - **Calcul plastique** : déplacements et rotations par rigidités sécantes (Mohr–Coulomb),
    comparaison avec le calcul élastique FHWA.
  - **Vérification de la rupture** : excentricité, contraintes, portance, glissement, renversement,
    capacités ultimes, cercles de Mohr.
  - **Rapport et exports** : rapport PDF complet (tableaux et figures) et classeur Excel (une feuille par tableau).
- Les sols sont nommés d'après leur module (`Sol E20`, `Sol E50`…).

## 6. Fidélité au notebook
Le moteur de calcul reprend les formules du notebook à l'identique. Il a été comparé au notebook
sur six jeux de données (cas de base, excentricité positive et négative, direction y avec semelle
rectangulaire, nappe, grande semelle avec fort effort P-Delta) : toutes les valeurs sont identiques.

Une seule différence de comportement : si l'inclinaison de la charge δ dépasse φ' (ou si φ' = 0 avec FH > 0),
le notebook s'arrête sur une erreur ; l'application signale que la portance sous charge inclinée
n'est pas calculable et affiche les autres résultats.

## 7. Limites et vérifications nécessaires
Cette application est une conversion du notebook, pas une certification du modèle de calcul. Avant toute utilisation de dimensionnement :
- vérifier les unités, hypothèses et conventions de signe ;
- confirmer les facteurs FHWA et leur domaine d'application ;
- vérifier les formules de portance, les surfaces effectives et les coefficients de sécurité ;
- vérifier le calcul des masses sismiques et de la période ;
- noter que la partie Mohr–Coulomb en déplacement/rotation utilise une dégradation sécante simplifiée des rigidités FHWA et n'est pas une résolution élastoplastique complète ;
- noter les choix repris tels quels du notebook : Hult utilise l'aire B·L diminuée de la section de la pile, le facteur d'interface Rinter n'est pas utilisé, et c' et φ' sont communs aux trois sols ;
- faire valider les résultats par un ingénieur géotechnicien/structure et les confronter aux normes applicables et aux données du site.

## 8. Déploiement en ligne
Pour rendre l'application accessible par un lien public, il faudra déployer le dossier sur un hébergeur compatible Streamlit (par exemple Streamlit Community Cloud) et relier un dépôt Git. Le lancement local ci-dessus fonctionne sans cette étape.
