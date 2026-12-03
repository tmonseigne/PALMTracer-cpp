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
void WriteAnalysisRow(double*& output, const size_t id, const std::span<const double> values, const std::span<const double> extra = {})
{
	// Le format DLL compte l'identifiant dans la longueur et termine le tableau par -1.
	*output++ = static_cast<double>(1 + values.size() + extra.size());
	*output++ = static_cast<double>(id);
	output    = std::ranges::copy(values, output).out;
	output    = std::ranges::copy(extra, output).out;
}

/// <summary>Écrit les lignes d'analyse avec les identifiants lus dans les trajectoires d'entrée.</summary>
void SendAnalysisTable(const std::vector<palm_tracer::tracking::Track>& tracks, const std::vector<std::vector<double>>& rows, double* output)
{
	if (output == nullptr) { throw std::invalid_argument{"Irregular2dArrayToOutputChecked: `output` nul."}; }
	for (size_t i = 0; i < rows.size(); ++i) {
		const auto& Row = rows[i];
		if (!Row.empty()) { WriteAnalysisRow(output, tracks[i].id, Row); }
	}
	*output = -1.0;
}

/// <summary>Projette un modèle du tableau commun dans le format historique de la DLL.</summary>
template <bool LegacyQualityBeforeLast = false, size_t N>
void SendFitTable(const std::vector<palm_tracer::tracking::Track>& tracks, const std::vector<fit_results>& rows,
                  std::optional<std::array<double, N>> fit_results::* model, double* output)
{
	if (output == nullptr) { throw std::invalid_argument{"Irregular2dArrayToOutputChecked: `output` nul."}; }
	for (size_t i = 0; i < rows.size(); ++i) {
		const auto& Row   = rows[i];
		const auto& Model = Row.*model;
		// L'interface actuelle ne transmet que les lignes avec un ajustement initial et un modèle global valides.
		if (!Row.initial || !Model) { continue; }
		const auto& Initial = *Row.initial;
		const std::array Common{Row.length, Row.intensity, Initial[0], Initial[1], Initial[2]};
		auto values = *Model;
		// Dans le format historique, la qualité précède la vitesse nette ou le rayon.
		if constexpr (LegacyQualityBeforeLast) { std::iter_swap(values.end() - 2, values.end() - 1); }
		WriteAnalysisRow(output, tracks[i].id, Common, values);
	}
	*output = -1.0;
}
} // namespace

bool AnalyzeTracks(const double* input, double* outputMSD, double* outputInd, double* outputFit, const uint64_t nRow,
                   const bool isMSD, const bool isInd, const bool is3D,
                   const double pixelSize, const double timeStep, const uint64_t fitMode, const double* fitParams)
{
	palm_tracer::tracking::Tracks tracks;
	// Charge XY avec la taille de pixel fournie. Z arrive déjà dans l'unité d'analyse.
	tracks.LoadTracks(input, nRow, pixelSize);
	const palm_tracer::tracking::analysis::TrackAnalysis Analysis(static_cast<size_t>(fitParams[0]), is3D, timeStep);
	// Conserve les trois tableaux ensemble jusqu'à ce que le calcul soit terminé, puis les sérialise.
	const auto& Tracks = tracks.GetTracks();
	const auto Results = Analysis.Compute(Tracks);

	// Les indicateurs de l'interface DLL gouvernent l'écriture. Une sortie désactivée peut avoir un tampon nul.
	if (isMSD) { SendAnalysisTable(Tracks, Results.msd, outputMSD); }
	if (isInd) { SendAnalysisTable(Tracks, Results.instantDiffusion, outputInd); }
	switch (fitMode) {
		case 0: break;
		case 2: SendFitTable<true>(Tracks, Results.fits, &fit_results::power, outputFit);
			break;
		case 3: SendFitTable<true>(Tracks, Results.fits, &fit_results::exponential, outputFit);
			break;
		default: SendFitTable(Tracks, Results.fits, &fit_results::linear, outputFit);
			break;
	}
	return true;
}
} // namespace palm_tracer::cpu
