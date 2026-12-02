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
#include <stdexcept>

#include "tracking/TrackAnalysis.hpp"
#include "tracking/Tracks.hpp"

namespace palm_tracer::cpu {
namespace {
/// <summary>Écrit les lignes d'analyse avec les identifiants lus dans les trajectoires d'entrée.</summary>
void SendAnalysisTable(const std::vector<palm_tracer::tracking::Track>& tracks, const std::vector<std::vector<double>>& rows, double* output)
{
	if (output == nullptr) { throw std::invalid_argument{"Irregular2dArrayToOutputChecked: `output` nul."}; }
	for (size_t i = 0; i < rows.size(); ++i) {
		const auto& Row = rows[i];
		if (Row.empty()) { continue; }
		// Le format DLL compte l'identifiant dans la longueur et termine le tableau par -1.
		*output++ = static_cast<double>(Row.size() + 1);
		*output++ = static_cast<double>(tracks[i].id);
		output    = std::ranges::copy(Row, output).out;
	}
	*output = -1.0;
}
} // namespace

bool AnalyzeTracks(const double* input, double* outputMSD, double* outputInd, double* outputFit, const uint64_t nRow,
                   const bool isMSD, const bool isInd, const bool is3D,
                   const double pixelSize, const double exposureTime, const uint64_t fitMode, const double* fitParams)
{
	palm_tracer::tracking::ComputesParams params = {
		.mode = palm_tracer::tracking::fit_mode::linear,
		.fitLength = static_cast<uint64_t>(fitParams[0]),
		.is3D = is3D,
		.pixelSize = pixelSize,
		.exposureTime = exposureTime
	};
	switch (fitMode) {
		case 2: {
			params.mode = palm_tracer::tracking::fit_mode::power;
			break;
		}
		case 3: {
			params.mode = palm_tracer::tracking::fit_mode::exponential;
			break;
		}
		default: break;
	}

	palm_tracer::tracking::Tracks tracks;
	// Charge XY avec la taille de pixel fournie. Z arrive déjà dans l'unité d'analyse.
	tracks.LoadTracks(input, nRow, pixelSize);
	const palm_tracer::tracking::analysis::TrackAnalysis Analysis(params);
	// Conserve les trois tableaux ensemble jusqu'à ce que le calcul soit terminé, puis les sérialise.
	const auto& Tracks = tracks.GetTracks();
	const auto Results = Analysis.Compute(Tracks);

	// Les indicateurs de l'interface DLL gouvernent l'écriture. Une sortie désactivée peut avoir un tampon nul.
	if (isMSD) { SendAnalysisTable(Tracks, Results.msd, outputMSD); }
	if (isInd) { SendAnalysisTable(Tracks, Results.instantDiffusion, outputInd); }
	if (fitMode != 0) { SendAnalysisTable(Tracks, Results.fit, outputFit); }
	return true;
}
} // namespace palm_tracer::cpu
