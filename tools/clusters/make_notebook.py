"""Build content/Astronomy/Clusters/clusters.ipynb (reuses stars.ipynb's hr_axes, opening and saving cells)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", ".."))
stars = json.load(open(os.path.join(REPO, "content/Astronomy/Stars_HR_Diagram/stars.ipynb")))
src = lambda i: "".join(stars["cells"][i]["source"])

def md(t): return {"cell_type": "markdown", "metadata": {}, "source": t}
def code(t): return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [], "source": t}

cells = [
    md("# Star clusters on the H-R diagram\n"
       "This activity plots real stars in two star clusters, the **Pleiades** and **M67**, measured by the Gaia space telescope.\n\n"
       "All the stars in one cluster formed at about the same time, from the same cloud, at the same distance from us.\n\n"
       "You won't hurt anything by experimenting. If you break it, close the tab and open the activity again to start over.\n\n"
       "When you're ready, run the next two code cells. The comments tell you what the code is doing."),
    stars["cells"][1],
    code(src(2)),
    code("# Read in the two clusters. Each row is one star.\n"
         "pleiades = pd.read_csv(\"pleiades.csv\")   # both files sit in the same folder as this notebook\n"
         "m67 = pd.read_csv(\"m67.csv\")"),
    md("## Part One\nRun the cells below to see the first rows of each table and how many stars each cluster has.\n\n"
       "The columns you will use are *temp* (surface temperature, K) and *absmag* (absolute magnitude in Gaia's G band).\n\n"
       "When you're ready, scroll down to **Part Two**."),
    code("pleiades.head(5)"),
    code("# (number of stars, number of columns)\nprint(\"Pleiades:\", pleiades.shape)\nprint(\"M67:\", m67.shape)"),
    md("## Part Two\nThe code below draws an H-R diagram for each cluster, with the same axes as the star catalogue activity: "
       "hotter stars on the left, brighter stars at the top.\n\n"
       "When you're ready, scroll down to **Part Three**."),
    code("plt.close('all')\nfig = plt.figure(figsize=(12, 5))\n\n"
         "plt.subplot(1, 2, 1)\nplt.scatter(pleiades.temp, pleiades.absmag, s=4, edgecolors='none')\nhr_axes()\n"
         "plt.title(\"Pleiades\")\nplt.ylabel(\"Absolute Magnitude\")\nplt.xlabel(\"Temperature (K)\")\n\n"
         "plt.subplot(1, 2, 2)\nplt.scatter(m67.temp, m67.absmag, s=4, edgecolors='none', color='darkorange')\nhr_axes()\n"
         "plt.title(\"M67\")\nplt.ylabel(\"Absolute Magnitude\")\nplt.xlabel(\"Temperature (K)\")\nplt.show()"),
    md("## Part Three\nThe code below draws both clusters on one H-R diagram.\n"),
    code("plt.close('all')\nfig = plt.figure(figsize=(10, 6))\n"
         "plt.scatter(pleiades.temp, pleiades.absmag, s=4, edgecolors='none', label=\"Pleiades\")\n"
         "plt.scatter(m67.temp, m67.absmag, s=4, edgecolors='none', color='darkorange', label=\"M67\")\n"
         "hr_axes()\nplt.legend()\nplt.title(\"Two clusters\")\nplt.ylabel(\"Absolute Magnitude\")\nplt.xlabel(\"Temperature (K)\")\nplt.show()"),
    md("## Credits\nThis activity was made for our class by Mr. Buchanan.\n\n"
       "Star data: European Space Agency mission Gaia, Data Release 3 (Gaia Collaboration, Vallenari et al. 2023). "
       "Cluster members: Hunt & Reffert 2023 (Astronomy & Astrophysics 673, A114), plus three bright Pleiades stars from van Leeuwen 2009. "
       "Temperatures were estimated from each star's Gaia colour using E. Mamajek's table of stellar colours and temperatures (Pecaut & Mamajek 2013). "
       "The *note* column flags stars whose values are less certain."),
    stars["cells"][17],
]
nb = {"cells": cells, "metadata": {"kernelspec": stars["metadata"]["kernelspec"], "language_info": stars["metadata"]["language_info"]},
      "nbformat": 4, "nbformat_minor": 5}
for i, c in enumerate(nb["cells"]):
    c["id"] = f"cell-{i:02d}"
out = os.path.join(REPO, "content/Astronomy/Clusters/clusters.ipynb")
json.dump(nb, open(out, "w"), indent=1)
print("wrote", out)
