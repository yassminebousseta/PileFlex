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
  - **Vérification de la rupture** : excentricité, contraintes, portance, glissement, renversement,
    capacités ultimes, cercles de Mohr.
  - **Rapport et exports** : rapport PDF complet (tableaux et figures) et classeur Excel (une feuille par tableau).
- Quatre sols sont étudiés. Ils sont définis par leur vitesse de cisaillement Vs, et les modules
  Gmax et Es en sont déduits automatiquement. Ils sont nommés d'après cette vitesse
  (`Sol 1 (Vs = 65 m/s)`, `Sol 2 (Vs = 102 m/s)`…).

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
- noter que l'application ne fait aucun calcul élastoplastique : les déplacements et rotations viennent uniquement du calcul élastique FHWA, et Mohr–Coulomb ne sert qu'aux vérifications de rupture ;
- noter les choix repris tels quels du notebook : Hult utilise l'aire B·L diminuée de la section de la pile, le facteur d'interface Rinter n'est pas utilisé, et c' et φ' sont communs aux trois sols ;
- faire valider les résultats par un ingénieur géotechnicien/structure et les confronter aux normes applicables et aux données du site.

## 8. Déploiement en ligne (Streamlit Community Cloud)
Le dossier `PileFlex` est prêt à être publié tel quel. Il contient :
- `requirements.txt` : les bibliothèques à installer, avec des plages de versions testées ;
- `.streamlit/config.toml` : impose le thème clair, pour lequel le style de l'application est prévu ;
- `.gitignore` : empêche de publier l'environnement local `.venv`, les caches et les secrets.

Le lancement local décrit plus haut fonctionne sans cette étape.

### Étape 1 — Mettre le code sur GitHub
1. Créer un compte gratuit sur <https://github.com> si besoin.
2. Créer un nouveau dépôt (bouton **New**), par exemple `pileflex`, **sans** README ni `.gitignore`
   (ils existent déjà dans le dossier). Un dépôt public suffit pour Streamlit Community Cloud.
3. Envoyer le contenu du dossier `PileFlex` à la racine du dépôt (pas le dossier parent), avec Git :
   ```bash
   git init -b main
   git add .
   git commit -m "PileFlex - première version"
   git remote add origin https://github.com/<votre-compte>/pileflex.git
   git push -u origin main
   ```
   Sans Git, on peut aussi utiliser **Add file → Upload files** sur la page du dépôt et y déposer
   `app.py`, `requirements.txt`, `README.md`, `Lancer_PileFlex_Windows.bat`, `.gitignore` et le
   dossier `.streamlit` (surtout pas `.venv`).

### Étape 2 — Déployer sur Streamlit Community Cloud
1. Aller sur <https://share.streamlit.io> et se connecter avec le compte GitHub.
2. Cliquer sur **Create app**, puis choisir de déployer une application depuis GitHub.
3. Renseigner :
   - **Repository** : `<votre-compte>/pileflex`
   - **Branch** : `main`
   - **Main file path** : `app.py`
   - **App URL** : le nom souhaité, par exemple `pileflex` (l'adresse sera alors `https://pileflex.streamlit.app` si ce nom est libre).
4. Dans **Advanced settings**, choisir **Python 3.12**.
5. Cliquer sur **Deploy**. La première installation prend quelques minutes, puis l'application s'ouvre
   à son adresse publique, que l'on peut partager.

### Mises à jour et mise en veille
- Chaque nouveau `git push` (ou fichier modifié sur GitHub) redéploie l'application automatiquement.
- Sans visite pendant plusieurs jours, l'application gratuite se met en veille : le premier visiteur
  clique sur le bouton de réveil et attend environ une minute.
