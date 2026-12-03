///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysis.cpp
/// <summary>Analyse des trajectoires : MSD, diffusion instantanée et métriques ajustées.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///-------------------------------------------------------------------------------------------------
#include "TrackAnalysis.hpp"

#include <algorithm>
#include <cmath>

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
	results.fits.resize(TrackCount);

	#pragma omp parallel for
	for (int i = 0; i < static_cast<int>(TrackCount); ++i) {
		const auto Index          = static_cast<size_t>(i);
		const Track& CurrentTrack = tracks[Index];

		auto& msd = results.msd[Index];
		computeMSD(CurrentTrack, 0, CurrentTrack.points.size(), msd);
		if (!msd.empty()) { computeFitMetrics(CurrentTrack, msd, results.fits[Index]); }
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
	if (fitLength_ < 1 || fitLength_ >= Points.size()) { return; }
	const size_t WindowSize = fitLength_ + 1; // Par exemple, cinq détections pour ajuster les écarts de 1 à 4 plans.
	// Le MSD d'une diffusion brownienne croît comme 2*d*D*t. La droite utilise k plans, donc t = k*Δt.
	const double SlopeDivisor = (is3D_ ? 6.0 : 4.0) * timeStep_;
	const auto WindowCount    = Points.size() - fitLength_; // Nombre de fenêtres complètes.
	result.assign(WindowCount, -1.0);

	#pragma omp parallel for
	for (int i = 0; i < static_cast<int>(WindowCount); ++i) {
		Fit fit(fit_mode::linear, fitLength_);
		std::vector<double> msd;
		// Seules les paires internes à cette fenêtre alimentent son MSD local.
		computeMSD(track, i, i + WindowSize, msd);
		// Une fenêtre avec des trous peut couvrir plus de plans que le nombre d'écarts à ajuster.
		if (msd.size() > fitLength_) { msd.resize(fitLength_); }
		if (msd.size() < fitLength_) { continue; }
		const double Score = fit.Compute(msd);

		// L'ajustement local exige une valeur de MSD pour chacun des écarts demandés.
		if ((Score < 0) || fit.HasBlink()) { continue; }
		const double D = fit.GetP()[0] / SlopeDivisor; // Seule la pente a de la droite ak+b donne D.
		result[i]      = D < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : D;
	}
}

//-------------------------------------------------------------------------------------------------
void TrackAnalysis::computeFitMetrics(const Track& track, const std::vector<double>& msd, FitResults& result) const
{
	if (msd.size() < 2) { return; }
	const auto& First         = track.points.front();
	const auto& Last          = track.points.back();
	const auto PlaneSpan      = static_cast<double>(Last.plane_ - First.plane_);
	const double SlopeDivisor = (is3D_ ? 6.0 : 4.0) * timeStep_; // 2*d*Δt

	result.length = PlaneSpan + 1;
	for (const auto& Detection : track.points) { result.intensity += Detection.intensity_; }

	// Le linéaire initial porte sur les petits écarts du MSD calculé sur toute la trajectoire.
	Fit fit(fit_mode::linear, fitLength_);
	const double InitialScore = fit.Compute(msd);
	if (!(InitialScore < 0) && !fit.HasBlink()) {
		const auto Values = fit.GetP();
		const double D    = Values[0] / SlopeDivisor;
		result.initial    = std::array{D < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : D, Values[1], InitialScore};
	}

	// Les trois modèles globaux utilisent le même MSD. Le solveur ignore les écarts sans paire.
	// Un ajustement initial indisponible ne rend pas les modèles globaux indisponibles.
	fit.SetMode(fit_mode::linear, msd.size());
	const double LinearScore = fit.Compute(msd);
	if (!(LinearScore < 0)) {
		const auto Values = fit.GetP();
		const double D    = Values[0] / SlopeDivisor;
		result.linear     = std::array{D < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : D, Values[1], LinearScore};
	}

	fit.SetMode(fit_mode::power, msd.size());
	const double PowerScore = fit.Compute(msd);
	if (!(PowerScore < 0)) {
		const auto Values           = fit.GetP();
		const auto DistancePerPlane = Last.GetDistance(First) / PlaneSpan;
		result.power                = std::array{Values[0], Values[1], DistancePerPlane / timeStep_, PowerScore};
	}

	fit.SetMode(fit_mode::exponential, msd.size());
	const double ExponentialScore = fit.Compute(msd);
	if (ExponentialScore < 0) { return; }
	const auto Values    = fit.GetP();
	const double Plateau = Values[0], TauInPlanes = Values[1], Origin = Values[2];

	// Après l'ajustement, repère les bornes du MSD observé en ignorant les écarts sans paire.
	const auto HasMSD        = [](const double value) { return value >= 0; };
	const auto FirstValidMSD = std::ranges::find_if(msd, HasMSD);
	const auto LastValidMSD  = std::find_if(msd.rbegin(), msd.rend(), HasMSD);
	const auto FirstValidLag = static_cast<double>(FirstValidMSD - msd.begin() + 1);
	const auto LastValidLag  = static_cast<double>(LastValidMSD.base() - msd.begin());

	// Lorsque tau sort de cette plage, les données ne couvrent pas la transition vers le plateau.
	const bool TauInRange = FirstValidLag <= TauInPlanes && TauInPlanes <= LastValidLag;
	const double Quality = TauInRange ? ExponentialScore : -1.0;
	const double Rise = Plateau - Origin;
	// Un domaine circulaire uniformément exploré en 2D a un plateau de déplacement quadratique égal à R².
	const bool RadiusAvailable = !is3D_ && Rise > 0 && TauInRange;
	const double Radius        = RadiusAvailable ? std::sqrt(Rise) : -1.0;
	result.exponential = std::array{Plateau, TauInPlanes * timeStep_, Origin, Radius, Quality};
}
} // namespace palm_tracer::tracking::analysis
