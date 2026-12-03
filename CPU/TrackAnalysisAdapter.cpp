///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysisAdapter.cpp
/// <summary>Orchestration et sérialisation des analyses demandées par la DLL.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///-------------------------------------------------------------------------------------------------
#include "TrackAnalysisAdapter.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <span>
#include <stdexcept>

#include "tracking/TrackAnalysis.hpp"
#include "tracking/Tracks.hpp"

namespace palm_tracer::cpu {
namespace {
using fit_results = palm_tracer::tracking::analysis::TrackAnalysis::FitResults;

/// <summary>Écrit une ligne irrégulière avec son identifiant et ses mesures.</summary>
void WriteAnalysisRow(double*& output, const size_t id, const std::span<const double> values)
{
	// Le format DLL compte l'identifiant dans la longueur et termine le tableau par -1.
	*output++ = static_cast<double>(1 + values.size());
	*output++ = static_cast<double>(id);
	output    = std::ranges::copy(values, output).out;
}

/// <summary>Écrit un bloc de fit ou les sentinelles correspondant à un ajustement indisponible.</summary>
template <size_t N>
void WriteFitBlock(double*& output, const std::optional<std::array<double, N>>& fit)
{
	if (fit) { output = std::ranges::copy(*fit, output).out; }
	else { output = std::fill_n(output, N, -1.0); }
}

/// <summary>Écrit une ligne de fits dans l'ordre initial, linéaire, puissance, exponentiel.</summary>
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

bool AnalyzeTracks(const double* input, double* outputMSD, double* outputInd, double* outputFit, const uint64_t nRow,
                   const bool isMSD, const bool isInd, const bool is3D,
                   const double pixelSize, const double timeStep, const uint64_t fitOutput, const double* fitParams)
{
	palm_tracer::tracking::Tracks tracks;
	// Charge XY avec la taille de pixel fournie. Z arrive déjà dans l'unité d'analyse.
	tracks.LoadTracks(input, nRow, pixelSize);
	const palm_tracer::tracking::analysis::TrackAnalysis Analysis(static_cast<size_t>(fitParams[0]), is3D, timeStep);
	const auto& Tracks = tracks.GetTracks();
	const auto Results = Analysis.Compute(Tracks);

	const bool WriteFits = fitOutput != 0;
	// Les sorties désactivées peuvent avoir un tampon nul.
	if ((isMSD && outputMSD == nullptr) || (isInd && outputInd == nullptr) || (WriteFits && outputFit == nullptr)) {
		throw std::invalid_argument{"Irregular2dArrayToOutputChecked: `output` nul."};
	}
	for (size_t i = 0; i < Results.size(); ++i) {
		const auto& Result = Results[i];
		const auto Id      = Tracks[i].id;
		if (isMSD && !Result.msd.empty()) { WriteAnalysisRow(outputMSD, Id, Result.msd); }
		if (isInd && !Result.instantDiffusion.empty()) { WriteAnalysisRow(outputInd, Id, Result.instantDiffusion); }
		if (WriteFits) { WriteFitRow(outputFit, Id, Result.fits); }
	}
	if (isMSD) { *outputMSD = -1.0; }
	if (isInd) { *outputInd = -1.0; }
	if (WriteFits) { *outputFit = -1.0; }
	return true;
}
} // namespace palm_tracer::cpu
