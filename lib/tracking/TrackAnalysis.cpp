///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysis.cpp
/// <summary>Analyse des trajectoires : MSD, diffusion instantanée et métriques ajustées.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///-------------------------------------------------------------------------------------------------
#include "TrackAnalysis.hpp"

#include "Fit.hpp"

namespace palm_tracer::tracking::analysis {
//-------------------------------------------------------------------------------------------------
TrackAnalysis::Results TrackAnalysis::Compute(const std::vector<Track>& tracks) const
{
	Results results;
	const auto TrackCount = tracks.size();
	// Réserve une ligne par trajectoire dans chaque tableau pour que les threads gardent le même ordre de sortie.
	results.msd.resize(TrackCount);
	results.instantDiffusion.resize(TrackCount);
	results.fit.resize(TrackCount);

	#pragma omp parallel for
	for (int i = 0; i < static_cast<int>(TrackCount); ++i) {
		const auto Index          = static_cast<size_t>(i);
		const Track& CurrentTrack = tracks[Index];

		auto& msd = results.msd[Index];
		computeMSD(CurrentTrack, 0, CurrentTrack.points.size(), msd);
		if (!msd.empty()) { computeFitMetrics(CurrentTrack, msd, results.fit[Index]); }
		// Chaque fenêtre construit son propre MSD local. Le MSD global agrège des paires extérieures à ces fenêtres.
		computeInstantDiffusion(CurrentTrack, results.instantDiffusion[Index]);
	}
	return results;
}

//-------------------------------------------------------------------------------------------------
void TrackAnalysis::computeMSD(const Track& track, const size_t start, const size_t end, std::vector<double>& msd)
{
	const auto& Points = track.points;
	// La plage [start, end[ couvre soit la trajectoire entière, soit une fenêtre d'Instant D.
	if (end - start < 2) { return; }                                     // Il faut au moins deux détections pour former une paire.
	const size_t MaxLag = Points[end - 1].plane_ - Points[start].plane_; // Écart maximal en plans, trous compris.

	// La ligne contient d'abord les sommes, puis les moyennes après division par le nombre de paires.
	msd.assign(MaxLag, 0.0);
	std::vector<size_t> counts(MaxLag, 0);

	// Regroupe les paires par écart de plans réel. L'indice des détections ne tient pas compte des plans manquants.
	for (size_t i = start; i < end - 1; ++i) {
		const Point& First = Points[i];
		for (size_t j = i + 1; j < end; ++j) {
			const Point& Second   = Points[j];
			const size_t LagIndex = (Second.plane_ - First.plane_) - 1; // Un écart d'un plan occupe la case 0.
			if (LagIndex >= MaxLag) { continue; }
			const double Distance = Second.GetDistance(First);
			msd[LagIndex] += Distance * Distance;
			counts[LagIndex]++;
		}
	}

	// Les écarts sans paire reçoivent -1. Une distance nulle reste une mesure valide.
	for (size_t i = 0; i < MaxLag; ++i) { msd[i] = counts[i] != 0 ? msd[i] / static_cast<double>(counts[i]) : -1.0; }
}

//-------------------------------------------------------------------------------------------------
void TrackAnalysis::computeInstantDiffusion(const Track& track, std::vector<double>& result) const
{
	const auto& Points = track.points;
	if (params_.fitLength < 1 || params_.fitLength >= Points.size()) { return; }
	const size_t WindowSize = params_.fitLength + 1; // Par exemple, cinq détections pour ajuster les écarts de 1 à 4 plans.
	// Le MSD d'une diffusion brownienne croît comme 2*d*D*t. La droite utilise k plans, donc t = k*Δt.
	const double SlopeDivisor = (params_.is3D ? 6.0 : 4.0) * params_.exposureTime;
	const auto WindowCount    = Points.size() - params_.fitLength; // Nombre de fenêtres complètes.
	result.assign(WindowCount, -1.0);
	auto fitParams = params_;
	fitParams.mode = fit_mode::linear; // Instant D ajuste une droite, quel que soit le modèle global sélectionné.

	#pragma omp parallel for
	for (int i = 0; i < static_cast<int>(WindowCount); ++i) {
		Fit fit(fitParams);
		std::vector<double> msd;
		// Seules les paires internes à cette fenêtre alimentent son MSD local.
		computeMSD(track, i, i + WindowSize, msd);
		// Une fenêtre avec des trous peut couvrir plus de plans que le nombre d'écarts à ajuster.
		if (msd.size() > params_.fitLength) { msd.resize(params_.fitLength); }
		if (msd.size() < params_.fitLength) { continue; }
		const double Score = fit.Compute(msd);

		// L'ajustement local exige une valeur de MSD pour chacun des écarts demandés.
		if ((Score < 0) || fit.HasBlink()) { continue; }
		const double D = fit.GetP()[0] / SlopeDivisor; // Seule la pente a de la droite ak+b donne D.
		result[i]      = D < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : D;
	}
}

//-------------------------------------------------------------------------------------------------
void TrackAnalysis::computeFitMetrics(const Track& track, const std::vector<double>& msd, std::vector<double>& result) const
{
	const auto& Points        = track.points;
	const double SlopeDivisor = (params_.is3D ? 6.0 : 4.0) * params_.exposureTime; // 2*d*Δt

	// Le linéaire initial porte sur les petits écarts du MSD calculé sur toute la trajectoire.
	auto fitParams = params_;
	fitParams.mode = fit_mode::linear;
	Fit fit(fitParams);
	double score                  = fit.Compute(msd);
	std::vector<double> fitValues = fit.GetP();
	// La ligne d'ajustement exige un linéaire initial valide sur tous les écarts demandés.
	if ((score < 0) || fit.HasBlink()) { return; }

	const double InitialD     = fitValues[0] / SlopeDivisor; // Coefficient de diffusion estimé aux petits écarts.
	const double InitialMSD   = fitValues[1];                // MSD prédit à zéro plan d'écart.
	const double InitialScore = score;                       // Corrélation de Pearson au carré.

	// Le modèle global utilise toute la série MSD. L'ajusteur ignore les écarts sans paire.
	fitParams.mode      = params_.mode;
	fitParams.fitLength = msd.size();

	fit.SetMode(fitParams);
	score     = fit.Compute(msd);
	fitValues = fit.GetP();
	if (score < 0) { return; }
	// Le rayon historique utilise a+b sous la racine, avec a le plateau et b la valeur du modèle à k0.
	if (params_.mode == fit_mode::exponential && fitValues[1] + fitValues[3] <= 0) { return; }

	// Alloue et remplit la ligne finale seulement si les deux ajustements ont abouti.
	result.resize(getFitResultSize(params_.mode));
	const auto PlaneSpan = static_cast<double>(Points.back().plane_ - Points.front().plane_);
	size_t column        = 0;
	result[column++]     = PlaneSpan + 1; // Étendue en plans, extrémités incluses, y compris les plans manquants.
	result[column]       = 0.0;
	for (const auto& Detection : Points) { result[column] += Detection.intensity_; } // Intensité totale de la trajectoire.
	column++;
	result[column++] = InitialD < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : InitialD;
	result[column++] = InitialMSD;
	result[column++] = InitialScore;

	// Conserve l'ordre historique des colonnes propres à chaque modèle dans le tampon de la DLL.
	switch (params_.mode) {
		case fit_mode::linear: {
			const double D   = fitValues[0] / SlopeDivisor; // Pente du linéaire global convertie en coefficient de diffusion.
			result[column++] = D < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : D;
			result[column++] = fitValues[1];
			result[column]   = score;
			break;
		}
		case fit_mode::power: {
			result[column++] = fitValues[0]; // Exposant α du modèle K*k^α + b.
			result[column++] = fitValues[1]; // Coefficient multiplicateur K.
			result[column++] = score;

			const auto& First = Points.front();
			const auto& Last  = Points.back();
			// Ramène le déplacement net à un plan, puis le divise par le temps entre plans pour obtenir la vitesse.
			const auto DistancePerPlane = Last.GetDistance(First) / static_cast<double>(Last.plane_ - First.plane_);
			result[column]              = DistancePerPlane / params_.exposureTime;
			break;
		}
		case fit_mode::exponential: {
			result[column++] = fitValues[1];                        // Plateau
			result[column++] = fitValues[2] / params_.exposureTime; // Valeur de tau selon la convention de l'export historique.
			result[column++] = fitValues[3];                        // Valeur du modèle à l'écart k0.
			result[column++] = score;
			result[column]   = std::sqrt(0.75 * (fitValues[1] + fitValues[3]));
			break;
		}
	}
}

//-------------------------------------------------------------------------------------------------
size_t TrackAnalysis::getFitResultSize(const fit_mode mode)
{
	switch (mode) {
		case fit_mode::linear: return 8;       // [L, I, Da, Db, Derr, a, b, err]
		case fit_mode::power: return 9;        // [L, I, Da, Db, Derr, α, a, err, μ(dist)]
		case fit_mode::exponential: return 10; // [L, I, Da, Db, Derr, a, τ, b, err, sqrt(3/4*(b+a))]
	}
	return 0;
}
} // namespace palm_tracer::tracking::analysis
