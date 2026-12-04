///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysis.hpp
/// <summary>Analyse des trajectoires : MSD, diffusion instantanée et métriques ajustées.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///
///-------------------------------------------------------------------------------------------------
#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

#include "TrackingPoint.hpp"

namespace palm_tracer::tracking::analysis {
/// <summary>Calcule le MSD, la diffusion et la vitesse instantanées ainsi que les ajustements de chaque trajectoire.</summary>
/// <remarks>
/// Le MSD global est calculé une fois, puis utilisé pour l'export et pour les ajustements sur toute la trajectoire.
/// La diffusion locale et la vitesse nette utilisent les mêmes fenêtres glissantes définies en plans.
/// Le tableau des ajustements réunit les résultats initiaux et ceux des trois modèles globaux.
/// </remarks>
class TrackAnalysis {
public:
	/// <summary>Métriques sur une trajectoire. La qualité est la dernière valeur de chaque ajustement.</summary>
	/// <remarks>Un bloc absent correspond à un ajustement indisponible ou rejeté.</remarks>
	struct FitResults {
		double length    = 0.0;                           ///< Étendue en plans, extrémités incluses.
		double intensity = 0.0;                           ///< Intensité totale des détections.
		std::optional<std::array<double, 3>> initial;     ///< Diffusion initiale, MSD extrapolé à zéro, qualité.
		std::optional<std::array<double, 3>> linear;      ///< Diffusion globale, MSD extrapolé à zéro, qualité.
		std::optional<std::array<double, 4>> power;       ///< Exposant, coefficient K, vitesse nette, qualité.
		std::optional<std::array<double, 5>> exponential; ///< Plateau, tau en secondes, MSD extrapolé à zéro, rayon 2D (-1 si indisponible), qualité.
	};

	/// <summary>Résultats d'analyse d'une trajectoire.</summary>
	struct Result {
		std::vector<double> msd;              ///< MSD par écart de plans.
		std::vector<double> instantDiffusion; ///< Diffusion locale par fenêtre, en µm²/s.
		std::vector<double> instantSpeed;     ///< Vitesse de déplacement net par fenêtre, en µm/s.
		FitResults fits;                      ///< Métriques initiales et globales.
	};

	/// <summary>Prépare les paramètres communs à toute l'analyse.</summary>
	/// <param name="fitLength">Nombre d'écarts pour le linéaire initial et écart entre les plans de début et de fin des fenêtres d'Instant D et d'Instant V.</param>
	/// <param name="is3D">Sélectionne le facteur de conversion de la pente en diffusion : 6 en 3D, 4 en 2D.</param>
	/// <param name="timeStep">Temps entre deux plans consécutifs, en secondes.</param>
	/// <param name="lastToExclude">Nombre de grands écarts de plans à retirer des ajustements globaux.</param>
	explicit TrackAnalysis(size_t fitLength = 0, bool is3D = false, double timeStep = 0.05, size_t lastToExclude = 0)
		: fitLength_(fitLength), is3D_(is3D), timeStep_(timeStep), lastToExclude_(lastToExclude) { }

	/// <summary>Calcule le MSD, la diffusion et la vitesse instantanées et les ajustements d'une trajectoire.</summary>
	/// <param name="track">Trajectoire dont les détections sont ordonnées par plans strictement croissants et les coordonnées exprimées en µm.
	/// En 2D, Z vaut zéro.</param>
	/// <returns>Séries de MSD, de diffusion et de vitesse, et blocs d'ajustement. Les mesures indisponibles dans les séries valent <c>-1</c>.</returns>
	[[nodiscard]] Result Compute(const Track& track) const;

	/// <summary>Analyse les trajectoires en parallèle avec les mêmes paramètres.</summary>
	/// <param name="tracks">Trajectoires préparées selon les mêmes conventions que pour une analyse individuelle.</param>
	/// <returns>Un résultat par trajectoire dans l'ordre d'entrée.</returns>
	[[nodiscard]] std::vector<Result> Compute(const std::vector<Track>& tracks) const;

private:
	size_t fitLength_;     ///< Nombre d'écarts du linéaire initial et écart entre les deux bornes des fenêtres instantanées.
	bool is3D_;            ///< Dimension utilisée dans la conversion de pente en diffusion.
	double timeStep_;      ///< Pas de temps entre deux plans consécutifs, en secondes.
	size_t lastToExclude_; ///< Nombre de grands écarts de plans retirés des ajustements globaux.

	/// <summary>Calcule le déplacement quadratique moyen (MSD) pour chaque écart possible entre deux plans.
	/// Pour deux détections \f$i\f$ et \f$j\f$, \f$p_i\f$ et \f$p_j\f$ sont leurs numéros de plan et \f$\mathbf r_i\f$ et \f$\mathbf r_j\f$ leurs positions.
	/// Pour un écart de \f$k\f$ plans, on moyenne les carrés des distances de toutes les paires qui satisfont \f$p_j-p_i=k\f$ :
	/// \f[
	/// \mathrm{MSD}(k)=\frac{1}{N_k}\sum_{\substack{\mathrm{start}\le i<j<\mathrm{end}\\p_j-p_i=k}}\lVert\mathbf r_j-\mathbf r_i\rVert^2.
	/// \f]
	/// \f$N_k\f$ est le nombre de paires à cet écart. Ainsi, avec des détections aux plans 10, 11 et 13, l'écart de 2 plans utilise la paire 11 → 13.
	/// L'écart est exprimé en plans et correspond à \f$k\Delta t\f$ secondes. Le MSD est en µm² lorsque les positions sont en µm.
	/// </summary>
	/// <param name="track">Trajectoire à analyser.</param>
	/// <param name="start">Indice inclus de la première détection.</param>
	/// <param name="end">Indice exclu après la dernière détection.</param>
	/// <param name="msd">Vecteur remplacé par le MSD à l'indice <c>k - 1</c>. Il reste inchangé avec moins de deux détections.</param>
	/// <remarks>
	/// Les plans sont strictement croissants. Un écart sans paire vaut <c>-1</c>. Le calcul énumère toutes les paires de la plage.
	/// La même fonction produit le MSD global sur la trajectoire entière ou le MSD local sur une fenêtre.
	/// </remarks>
	static void computeMSD(const Track& track, size_t start, size_t end, std::vector<double>& msd);

	static constexpr double MINIMUM_INSTANT_DIFFUSION = 1e-5; ///< Plancher historique des coefficients de diffusion exportés (µm²/s).

	/// <summary>Estime Instant D et Instant V dans chaque fenêtre glissante de la trajectoire.
	/// Avec \f$L=\mathrm{fitLength}\f$, la fenêtre va du plan \f$p\f$ au plan \f$p+L\f$ inclus et avance d'un plan à la fois.
	/// On calcule le MSD des paires internes à la fenêtre et on ajuste une droite aux valeurs \f$M_k\f$ des écarts disponibles \f$k\in K\subseteq\{1,\ldots,L\}\f$ :
	/// \f[
	/// \min_{a,b}\sum_{k\in K} \bigl(M_k-(ak+b)\bigr)^2,\qquad D_{\mathrm{local}}=\frac{a}{2d\,\Delta t}.
	/// \f]
	/// \f$a\f$ est la pente en µm²/plan et \f$b\f$ la valeur prédite à zéro plan d'écart en µm². Seule la pente intervient dans le calcul de diffusion.
	/// Le facteur \f$2d\f$ vaut 4 en 2D et 6 en 3D. \f$\Delta t\f$ est le temps entre plans en secondes et \f$D_{\mathrm{local}}\f$ est en µm²/s.
	/// Avec <c>Fit Length = 4</c>, une fenêtre couvre cinq plans, avec jusqu'à cinq détections et quatre valeurs de MSD.
	/// La vitesse nette utilise les positions aux deux extrémités, en µm, et leurs numéros de plans :
	/// \f[V_p=\frac{\lVert\mathbf r_{p+L}-\mathbf r_p\rVert}{L\,\Delta t}.\f]
	/// Les plans manquants comptent dans le temps écoulé. Des extrémités confondues donnent une vitesse nulle.
	/// </summary>
	/// <param name="track">Trajectoire à analyser, avec Z nul en analyse 2D et toutes les coordonnées dans la même unité.</param>
	/// <param name="result">Deux séries de taille \f$\max(0,N-L)\f$ pour \f$N\f$ plans entre les extrémités de la trajectoire, bornes incluses, et \f$L\ge 1\f$.
	/// Elles restent vides avec moins de deux détections ou si la longueur de fenêtre est nulle.</param>
	/// <remarks>
	/// Sans détection au plan de début, les deux mesures valent <c>-1</c>. Sans détection au plan de fin, Instant V vaut <c>-1</c>.
	/// Instant D vaut <c>-1</c> si moins de deux écarts ont un MSD disponible ou si le fit échoue.
	/// Le coefficient de diffusion des fenêtres valides est borné inférieurement par <c>MINIMUM_INSTANT_DIFFUSION</c>.
	/// Une fenêtre sans fit de diffusion peut fournir une vitesse si ses extrémités et sa durée permettent un calcul fini.
	/// </remarks>
	void computeInstantMetrics(const Track& track, Result& result) const;

	/// <summary>Calcule les métriques du fit linéaire initial et des trois modèles globaux sur le même MSD.
	/// Le linéaire initial utilise les écarts de 1 à <c>fitLength_</c> plans.
	/// Les ajustements globaux utilisent les écarts avec au moins une paire après retrait des <c>lastToExclude_</c> plus grands écarts de plans.
	/// </summary>
	/// <param name="track">Trajectoire non vide à analyser.</param>
	/// <param name="msd">MSD global, indexé par écart en plans.</param>
	/// <param name="result">Métriques et valeurs ajustées. Seuls les ajustements qui aboutissent ont un résultat.</param>
	/// <remarks>
	/// Les modèles globaux sont la droite \f$ak+b\f$, la loi de puissance \f$Kk^\alpha+b\f$ et l'exponentielle \f$B+(A-B)(1-\exp(-k/\tau_k))\f$.
	/// L'ajusteur minimise la somme des résidus au carré. Le score est le carré de la corrélation de Pearson entre le MSD observé et le MSD prédit.
	/// Pour chaque droite, le coefficient de diffusion est \f$a/(2d\,\Delta t)\f$ avec le plancher historique.
	/// Pour l'exponentielle, \f$A\f$ est le plateau, \f$B\f$ est le MSD extrapolé à zéro et \f$\tau=\tau_k\Delta t\f$ est le temps caractéristique.
	/// L'ajustement exponentiel est conservé si tau est compris entre le premier et le dernier écart utilisés.
	/// Le rayon est calculé par \f$\sqrt{A-B}\f$ en 2D lorsque \f$A>B\f$.
	/// </remarks>
	void computeFitMetrics(const Track& track, const std::vector<double>& msd, FitResults& result) const;
};
} // namespace palm_tracer::tracking::analysis
