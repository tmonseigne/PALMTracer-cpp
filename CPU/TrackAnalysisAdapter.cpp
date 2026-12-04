///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysisAdapter.cpp
/// <summary>Orchestration et sérialisation des quatre tableaux d'analyse pour la DLL.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///
///-------------------------------------------------------------------------------------------------
#include "TrackAnalysisAdapter.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <span>

#include "tracking/TrackAnalysis.hpp"
#include "tracking/Tracks.hpp"

namespace palm_tracer::cpu {
namespace {
using fit_results = palm_tracer::tracking::analysis::TrackAnalysis::FitResults;

/// <summary>Écrit une ligne de mesures de longueur variable.</summary>
/// <param name="output">Curseur avancé derrière la ligne écrite.</param>
/// <param name="id">Identifiant de la trajectoire.</param>
/// <param name="values">Mesures de la trajectoire.</param>
void WriteAnalysisRow(double*& output, const size_t id, const std::span<const double> values)
{
	// Le format DLL compte l'identifiant dans la longueur et termine le tableau par -1.
	*output++ = static_cast<double>(1 + values.size());
	*output++ = static_cast<double>(id);
	output    = std::ranges::copy(values, output).out;
}

/// <summary>Écrit un bloc d'ajustement, rempli de <c>-1</c> si le bloc est absent.</summary>
/// <typeparam name="N">Nombre de valeurs du bloc.</typeparam>
/// <param name="output">Curseur avancé de <c>N</c> valeurs.</param>
/// <param name="fit">Bloc qui contient les métriques lorsqu'il est disponible.</param>
template <size_t N>
void WriteFitBlock(double*& output, const std::optional<std::array<double, N>>& fit)
{
	if (fit) { output = std::ranges::copy(*fit, output).out; }
	else { output = std::fill_n(output, N, -1.0); }
}

/// <summary>Écrit les métadonnées et les blocs initial, linéaire, puissance et exponentiel.</summary>
/// <param name="output">Curseur avancé derrière la ligne écrite.</param>
/// <param name="id">Identifiant de la trajectoire.</param>
/// <param name="fits">Métadonnées et résultats d'ajustement de la trajectoire.</param>
void WriteFitRow(double*& output, const size_t id, const fit_results& fits)
{
	constexpr double ColumnCount = 3 + 3 + 3 + 4 + 5; // Identifiant, longueur, intensité, puis quatre blocs de fit.
	*output++                    = ColumnCount;
	*output++                    = static_cast<double>(id);
	*output++                    = fits.length;
	*output++                    = fits.intensity;
	WriteFitBlock(output, fits.initial);
	WriteFitBlock(output, fits.linear);
	WriteFitBlock(output, fits.power);
	WriteFitBlock(output, fits.exponential);
}
} // namespace

bool AnalyzeTracks(const double* input, double* outputMSD, double* outputInstantDiffusion, double* outputInstantSpeed, double* outputFit,
                   const uint64_t nRow, const bool is3D, const double pixelSize, const double timeStep,
                   const uint64_t fitLength, const uint64_t lastToExclude)
{
	if ((input == nullptr && nRow != 0) || outputMSD == nullptr || outputInstantDiffusion == nullptr
	    || outputInstantSpeed == nullptr || outputFit == nullptr) { return false; }

	tracking::Tracks tracks;
	tracks.LoadTracks(input, nRow, pixelSize);
	const tracking::analysis::TrackAnalysis Analysis(fitLength, is3D, timeStep, lastToExclude);
	const auto& Tracks = tracks.GetTracks();
	const auto Results = Analysis.Compute(Tracks);

	for (size_t i = 0; i < Results.size(); ++i) {
		const auto& Result = Results[i];
		const auto Id      = Tracks[i].id;
		if (!Result.msd.empty()) { WriteAnalysisRow(outputMSD, Id, Result.msd); }
		if (!Result.instantDiffusion.empty()) { WriteAnalysisRow(outputInstantDiffusion, Id, Result.instantDiffusion); }
		if (!Result.instantSpeed.empty()) { WriteAnalysisRow(outputInstantSpeed, Id, Result.instantSpeed); }
		WriteFitRow(outputFit, Id, Result.fits);
	}
	*outputMSD              = -1.0;
	*outputInstantDiffusion = -1.0;
	*outputInstantSpeed     = -1.0;
	*outputFit              = -1.0;
	return true;
}
} // namespace palm_tracer::cpu
