///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysis.cpp
/// <summary>Analyse des trajectoires : MSD, diffusion instantanée et métriques ajustées.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///
///-------------------------------------------------------------------------------------------------
#include "TrackAnalysis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <span>

#include "Fit.hpp"

namespace palm_tracer::tracking::analysis {
//-------------------------------------------------------------------------------------------------
TrackAnalysis::Result TrackAnalysis::Compute(const Track& track) const
{
	Result result;
	computeMSD(track, 0, track.points.size(), result.msd);
	if (!track.points.empty()) { computeFitMetrics(track, result.msd, result.fits); }
	computeInstantMetrics(track, result);
	return result;
}

//-------------------------------------------------------------------------------------------------
std::vector<TrackAnalysis::Result> TrackAnalysis::Compute(const std::vector<Track>& tracks) const
{
	std::vector<Result> results(tracks.size());
	const auto TrackCount = static_cast<int>(tracks.size());
	// Chaque thread écrit à l'indice de la trajectoire analysée.
	#pragma omp parallel for
	for (int i = 0; i < TrackCount; ++i) {
		const auto Index = static_cast<size_t>(i);
		results[Index]   = Compute(tracks[Index]);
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
void TrackAnalysis::computeInstantMetrics(const Track& track, Result& result) const
{
	const auto& Points = track.points;
	if (fitLength_ == 0 || Points.size() < 2) { return; }
	// Écart entre le premier et le dernier plan. Les trous comptent dans cette durée.
	const size_t FirstPlane = Points.front().plane_;
	const size_t PlaneSpan  = Points.back().plane_ - FirstPlane;
	if (fitLength_ > PlaneSpan) { return; }

	// Chaque plan de départ a une case, même s'il ne contient aucune détection.
	const size_t WindowCount = PlaneSpan - fitLength_ + 1;
	result.instantDiffusion.assign(WindowCount, -1.0);
	result.instantSpeed.assign(WindowCount, -1.0);

	// Fit Length est déjà positif. Le constructeur reçoit le pas de temps sans le valider.
	const double Elapsed = static_cast<double>(fitLength_) * timeStep_;
	if (Elapsed <= 0 || !std::isfinite(Elapsed)) { return; }

	// Le MSD d'une diffusion brownienne croît comme 2*d*D*t. La droite utilise k plans, donc t = k*Δt.
	const double SlopeDivisor = (is3D_ ? 6.0 : 4.0) * timeStep_;

	// Recherche dichotomique du premier départ trop tardif. Les détections sont triées par plan.
	const size_t LastStartPlane = Points.back().plane_ - fitLength_;
	const auto LastStart        = std::ranges::upper_bound(Points, LastStartPlane, {}, &Point::plane_);
	const auto StartCount       = static_cast<int>(LastStart - Points.begin());

	#pragma omp parallel for
	for (int i = 0; i < StartCount; ++i) {
		const auto& First        = Points[i];
		const size_t WindowIndex = First.plane_ - FirstPlane;
		const size_t EndPlane    = First.plane_ + fitLength_;
		// Cherche la première détection au plan de fin ou après. En cas de trou, elle fixe la borne exclue du MSD local.
		const auto Last = std::ranges::lower_bound(std::ranges::subrange(Points.begin() + i + 1, Points.end()), EndPlane, {}, &Point::plane_);

		// La vitesse nette exige une détection exactement au plan de fin.
		const bool HasEnd = Last != Points.end() && Last->plane_ == EndPlane;
		if (HasEnd) {
			const double Speed = Last->GetDistance(First) / Elapsed;
			if (std::isfinite(Speed)) { result.instantSpeed[WindowIndex] = Speed; }
		}

		// Le MSD local utilise uniquement les détections présentes jusqu'au plan de fin inclus.
		const size_t End = static_cast<size_t>(Last - Points.begin()) + (HasEnd ? 1 : 0);
		std::vector<double> msd;
		computeMSD(track, static_cast<size_t>(i), End, msd);
		if (msd.size() < 2) { continue; }

		// L'ajustement ignore les écarts sans paire et exige au moins deux valeurs de MSD valides.
		Fit fit(fit_mode::linear, msd.size());
		const double Score = fit.Compute(msd);
		if (Score < 0 || !std::isfinite(Score)) { continue; }
		const double D = fit.GetP()[0] / SlopeDivisor; // Seule la pente a de la droite ak+b donne D.
		if (std::isfinite(D)) { result.instantDiffusion[WindowIndex] = std::max(MINIMUM_INSTANT_DIFFUSION, D); }
	}
}

//-------------------------------------------------------------------------------------------------
void TrackAnalysis::computeFitMetrics(const Track& track, const std::vector<double>& msd, FitResults& result) const
{
	const auto& First    = track.points.front();
	const auto& Last     = track.points.back();
	const auto PlaneSpan = static_cast<double>(Last.plane_ - First.plane_);

	// La ligne de synthèse conserve ses métadonnées même sans assez d'écarts pour ajuster un modèle.
	result.length = PlaneSpan + 1;
	for (const auto& Detection : track.points) { result.intensity += Detection.intensity_; }
	if (msd.size() < 2) { return; }
	const double SlopeDivisor = (is3D_ ? 6.0 : 4.0) * timeStep_; // 2*d*Δt

	// Un paramètre non fini rend le bloc entier inexploitable.
	const auto StoreIfFinite = [](auto& block, const auto& values) {
		if (std::ranges::all_of(values, [](const double value) { return std::isfinite(value); })) { block = values; }
	};

	// Le linéaire initial porte sur les petits écarts du MSD calculé sur toute la trajectoire.
	Fit fit(fit_mode::linear, fitLength_);
	const double InitialScore = fit.Compute(msd);
	if (!(InitialScore < 0) && !fit.HasBlink()) {
		const auto Values = fit.GetP();
		const double D    = Values[0] / SlopeDivisor;
		if (std::isfinite(D)) {
			StoreIfFinite(result.initial, std::array{D < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : D, Values[1], InitialScore});
		}
	}

	// La coupure s'applique aux écarts de plans. Le solveur ignore ensuite les écarts conservés sans paire.
	const size_t GlobalLength = msd.size() - std::min(msd.size(), lastToExclude_);
	if (GlobalLength < 2) { return; }
	fit.SetMode(fit_mode::linear, GlobalLength);
	const double LinearScore = fit.Compute(msd);
	if (!(LinearScore < 0)) {
		const auto Values = fit.GetP();
		const double D    = Values[0] / SlopeDivisor;
		if (std::isfinite(D)) {
			StoreIfFinite(result.linear, std::array{D < MINIMUM_INSTANT_DIFFUSION ? MINIMUM_INSTANT_DIFFUSION : D, Values[1], LinearScore});
		}
	}

	fit.SetMode(fit_mode::power, GlobalLength);
	const double PowerScore = fit.Compute(msd);
	if (!(PowerScore < 0)) {
		const auto Values           = fit.GetP();
		const auto DistancePerPlane = Last.GetDistance(First) / PlaneSpan;
		StoreIfFinite(result.power, std::array{Values[0], Values[1], DistancePerPlane / timeStep_, PowerScore});
	}

	fit.SetMode(fit_mode::exponential, GlobalLength);
	const double ExponentialScore = fit.Compute(msd);
	if (ExponentialScore < 0) { return; }
	const auto Values    = fit.GetP();
	const double Plateau = Values[0], TauInPlanes = Values[1], Origin = Values[2];

	// Tau est évalué sur les écarts réellement utilisés par le fit, avec la coupure et les trous.
	const auto GlobalMSD     = std::span(msd).first(GlobalLength);
	const auto HasMSD        = [](const double value) { return value >= 0; };
	const auto FirstValidMSD = std::ranges::find_if(GlobalMSD, HasMSD);
	const auto LastValidMSD  = std::find_if(GlobalMSD.rbegin(), GlobalMSD.rend(), HasMSD);
	const auto FirstValidLag = static_cast<double>(FirstValidMSD - GlobalMSD.begin() + 1);
	const auto LastValidLag  = static_cast<double>(LastValidMSD.base() - GlobalMSD.begin());

	// Lorsque tau sort de cette plage, les données ne couvrent pas la transition vers le plateau.
	const bool TauInRange = FirstValidLag <= TauInPlanes && TauInPlanes <= LastValidLag;
	if (!TauInRange) { return; }
	const double Rise = Plateau - Origin;
	// Un domaine circulaire uniformément exploré en 2D a un plateau de déplacement quadratique égal à R².
	const bool RadiusAvailable = !is3D_ && Rise > 0;
	const double Radius        = RadiusAvailable ? std::sqrt(Rise) : -1.0;
	StoreIfFinite(result.exponential, std::array{Plateau, TauInPlanes * timeStep_, Origin, Radius, ExponentialScore});
}
} // namespace palm_tracer::tracking::analysis
