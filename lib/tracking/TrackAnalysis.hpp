///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysis.hpp
/// <summary>Analyse des trajectoires : MSD, diffusion instantanée et métriques ajustées.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///-------------------------------------------------------------------------------------------------
#pragma once

#include <cstddef>
#include <vector>
#include "ComputesParams.hpp"
#include "TrackingPoint.hpp"

namespace palm_tracer::tracking::analysis {
/// <summary>Calcule le MSD global, la diffusion locale et les métriques d'ajustement pour chaque trajectoire.</summary>
/// <remarks>
/// Le MSD global est calculé une fois, puis utilisé pour l'export et pour les ajustements sur toute la trajectoire.
/// La diffusion locale utilise les MSD recalculés à l'intérieur de chaque fenêtre de détections.
/// Les trois tableaux sont calculés systématiquement. L'adaptateur DLL détermine ensuite lesquels transmettre et ajoute les identifiants.
/// </remarks>
class TrackAnalysis {
public:
	/// <summary>Tableaux d'analyse dans l'ordre des trajectoires d'entrée. Les lignes contiennent uniquement les valeurs calculées.</summary>
	struct Results {
		std::vector<std::vector<double>> msd;              ///< MSD par écart de plans.
		std::vector<std::vector<double>> instantDiffusion; ///< Diffusion locale par fenêtre.
		std::vector<std::vector<double>> fit;              ///< Métriques du modèle sélectionné.
	};

	/// <summary>Prépare les paramètres communs aux calculs d'une analyse.</summary>
	/// <param name="params">Dimension, calibrage temporel, longueur et mode d'ajustement.</param>
	explicit TrackAnalysis(const ComputesParams& params) : params_(params) { }

	/// <summary>Calcule les trois tableaux en parallèle par trajectoire.</summary>
	/// <param name="tracks">Trajectoires à analyser, avec des détections triées par plan.</param>
	/// <returns>Une ligne par trajectoire dans chaque tableau. La ligne est vide si le calcul correspondant ne fournit aucun résultat.</returns>
	[[nodiscard]] Results Compute(const std::vector<Track>& tracks) const;

private:
	ComputesParams params_; ///< Paramètres partagés par les analyses.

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
	/// <param name="msd">Ligne indexée par <c>k - 1</c>, vide si la plage contient moins de deux détections.</param>
	/// <remarks>
	/// Les plans sont strictement croissants. Un écart sans paire vaut <c>-1</c>. Le calcul énumère toutes les paires de la plage.
	/// La même fonction produit le MSD global sur la trajectoire entière ou le MSD local sur une fenêtre.
	/// </remarks>
	static void computeMSD(const Track& track, size_t start, size_t end, std::vector<double>& msd);

	static constexpr double MINIMUM_INSTANT_DIFFUSION = 1e-5; ///< Plancher historique des coefficients de diffusion exportés (µm²/s).

	/// <summary>Estime le coefficient de diffusion local (Instant D) dans chaque fenêtre glissante de la trajectoire.
	/// Avec \f$L=\mathrm{fitLength}\f$, la fenêtre contient \f$L+1\f$ détections successives et avance d'une détection à la fois.
	/// On calcule le MSD des paires internes à la fenêtre et on ajuste une seule droite aux valeurs \f$M_k\f$ des écarts de 1 à \f$L\f$ plans :
	/// \f[
	/// \min_{a,b}\sum_{k=1}^{L} \bigl(M_k-(ak+b)\bigr)^2,\qquad D_{\mathrm{local}}=\frac{a}{2d\,\Delta t}.
	/// \f]
	/// \f$a\f$ est la pente en µm²/plan et \f$b\f$ la valeur prédite à zéro plan d'écart en µm². Seule la pente intervient dans le calcul de diffusion.
	/// Le facteur \f$2d\f$ vaut 4 en 2D et 6 en 3D. \f$\Delta t\f$ est le temps entre plans en secondes et \f$D_{\mathrm{local}}\f$ est en µm²/s.
	/// Avec <c>Fit Length = 4</c>, chaque fenêtre contient cinq détections et fournit une valeur de diffusion à partir de quatre valeurs de MSD.
	/// </summary>
	/// <param name="track">Trajectoire à analyser, avec Z nul en analyse 2D et toutes les coordonnées dans la même unité.</param>
	/// <param name="result">Ligne de taille \f$\max(0,N-L)\f$ pour \f$N\f$ détections et \f$L\ge 1\f$. Elle est vide si la longueur de fit est nulle.</param>
	/// <remarks>
	/// Un écart sans paire parmi les \f$L\f$ écarts requis ou un échec de l'ajustement donne <c>-1</c> pour la fenêtre.
	/// Le coefficient des fenêtres valides est borné inférieurement par <c>MINIMUM_INSTANT_DIFFUSION</c>.
	/// </remarks>
	void computeInstantDiffusion(const Track& track, std::vector<double>& result) const;

	/// <summary>Calcule le linéaire initial et le modèle global sélectionné à partir du MSD de toute la trajectoire.
	/// Le linéaire initial utilise les écarts de 1 à <c>fitLength</c> plans. Le modèle global utilise tous les écarts disponibles.
	/// </summary>
	/// <param name="track">Trajectoire non vide à analyser.</param>
	/// <param name="msd">MSD global, indexé par écart en plans.</param>
	/// <param name="result">Ligne de métriques, laissée vide si l’ajustement initial ou global échoue.</param>
	/// <remarks>
	/// Les deux ajustements utilisent l'écart \f$k\f$ entre plans comme abscisse. Les modèles globaux sont la droite \f$ak+b\f$,
	/// la loi de puissance \f$Kk^\alpha+b\f$ et l'exponentielle \f$a+(b-a)\exp[-(k-k_0)/\tau_k]\f$.
	/// L'ajusteur minimise la somme des résidus au carré. Le score exporté est le carré de la corrélation de Pearson
	/// entre le MSD observé et le MSD prédit sur les écarts utilisés.
	/// Dans les deux calculs linéaires, le coefficient de diffusion exporté est \f$a/(2d\,\Delta t)\f$, avec le plancher historique.
	/// </remarks>
	void computeFitMetrics(const Track& track, const std::vector<double>& msd, std::vector<double>& result) const;

	/// <summary>Retourne le nombre d'éléments dans le tableau final attendu pour le <see cref="fit_mode"/> courant.</summary>
	/// <returns>
	/// \f[
	/// \begin{cases}
	/// 8 & \text{pour } \mathtt{fit\_mode::linear} \quad & ([L, I, D_a, D_b, D_{err}, a, b, err])\\[2pt]
	/// 9 & \text{pour } \mathtt{fit\_mode::power} \quad & ([L, I, D_a, D_b, D_{err}, α, a, err, \mu(\text{dist})])\\[2pt]
	/// 10 & \text{pour } \mathtt{fit\_mode::exponential} \quad & ([L, I, D_a, D_b, D_{err}, a, \tau, b, err, \sqrt{\frac{3}{4}\times(b+a)}])
	/// \end{cases}
	/// \f]
	/// </returns>
	/// <remarks>En cas de <paramref name="mode"/> non reconnu, retourne <c>0</c> (à éviter en pratique).</remarks>
	static size_t getFitResultSize(fit_mode mode);
};
} // namespace palm_tracer::tracking::analysis
