#include "TestUtils.hpp"
#include "tracking/Fit.hpp"
#include "tracking/TrackAnalysis.hpp"
#include "tracking/Tracks.hpp"

#include <array>
#include <cmath>
#include <optional>
#include <utility>

namespace palm_tracer::tracking {
namespace {
/// <summary>Aplatit les huit colonnes du format de suivi commun aux deux langages.</summary>
std::vector<double> FlattenTrackRows(const Table& table) { return Flatten(table, {0, 1, 2, 3, 4, 5, 6, 7}); }

/// <summary>Charge les trajectoires et annule Z pour les calculs 2D.</summary>
Tracks LoadTracksData(const bool is3D)
{
	auto table = LoadCsv(InputPath / "tracking2.csv");
	if (!is3D) { for (auto& row : table) { row[5] = 0; } }
	const auto Input = FlattenTrackRows(table);
	Tracks result;
	result.LoadTracks(Input.data(), table.size(), 1.0);
	return result;
}

/// <summary>Compare les mesures internes au CSV, dont la première colonne contient l'identifiant écrit par la DLL.</summary>
void ExpectAnalysisNear(const Table& actual, Table expected, const double absolute = 1e-5, const double relative = 0.0)
{
	for (auto& row : expected) { if (!row.empty()) { row.erase(row.begin()); } }
	ExpectTableNear(actual, expected, absolute, relative);
}

/// <summary>Compare le bloc initial et un modèle global à une référence CSV historique.</summary>
template <size_t N>
void ExpectFitNear(const analysis::TrackAnalysis::Results& results, const Table& expected,
                   std::optional<std::array<double, N>> analysis::TrackAnalysis::FitResults::* model,
                   const double relative)
{
	Table actual;
	for (const auto& fit : results.fits) {
		const auto& Model = fit.*model;
		if (!fit.initial || !Model) { continue; }
		const auto& Initial = *fit.initial;
		std::vector<double> row{fit.length, fit.intensity, Initial[0], Initial[1], Initial[2]};
		row.insert(row.end(), Model->begin(), Model->end());
		actual.push_back(std::move(row));
	}
	ExpectAnalysisNear(actual, expected, 1e-5, relative);
}

/// <summary>Calculs calibrés avec et sans coordonnée axiale.</summary>
class TrackAnalysisDimensionTests : public testing::TestWithParam<bool> { };
} // namespace

/// <summary>Vérifie le MSD à chaque écart de plans pour des trajectoires discontinues.</summary>
TEST(TrackAnalysisTests, MSDWithGaps)
{
	const std::vector<double> InitialTracks = {
		1, 1, 1, 1, 1, 1, 1, 1,
		1, 5, 2, 2, 1, 1, 2, 2,

		2, 1, 3, 1, 1, 1, 3, 3,
		2, 2, 4, 2, 2, 1, 4, 4,
		2, 3, 5, 3, 0, 3, 7, 7,
		2, 4, 6, 7, 4, 5, 8, 8,

		3, 1, 7, 1, 1, 1, 11, 11,
		3, 2, 8, 3, 1, 1, 12, 12,
		3, 6, 9, 8, 1, 1, 13, 13,
		3, 7, 10, 2, 1, 1, 14, 14,
	};
	const std::vector<std::vector<double>> Ref = {
		{1, -1, -1, -1, 1},
		{2, 15.6666667, 27, 61},
		{3, 20, -1, -1, 25, 25, 1},
	};
	Tracks tracks;
	tracks.LoadTracks(InitialTracks.data(), 10, 1);
	const auto Results = analysis::TrackAnalysis{}.Compute(tracks.GetTracks());
	ExpectAnalysisNear(Results.msd, Ref);
}

/// <summary>Compare tous les lags MSD aux références 2D et 3D.</summary>
TEST_P(TrackAnalysisDimensionTests, MSD)
{
	const auto Tracks  = LoadTracksData(GetParam());
	const auto Results = analysis::TrackAnalysis{}.Compute(Tracks.GetTracks());
	ExpectAnalysisNear(Results.msd, LoadCsv(InputPath / "ref" / (GetParam() ? "tracking2-MSD-True.csv" : "tracking2-MSD-False.csv")));
}

/// <summary>Compare le modèle linéaire et les métriques initiales aux références 2D et 3D.</summary>
TEST_P(TrackAnalysisDimensionTests, Fit)
{
	const auto Tracks = LoadTracksData(GetParam());
	const analysis::TrackAnalysis Analysis(4, GetParam(), 1);
	const auto Results = Analysis.Compute(Tracks.GetTracks());
	ExpectFitNear(Results, LoadCsv(InputPath / "ref" / (GetParam() ? "tracking2-Fit-True.csv" : "tracking2-Fit-False.csv")),
	              &analysis::TrackAnalysis::FitResults::linear, 1e-5);
}

INSTANTIATE_TEST_SUITE_P(, TrackAnalysisDimensionTests, testing::Bool(),
                           [](const testing::TestParamInfo<bool>& info) { return info.param ? "Spatial3D" : "Planar2D"; });

/// <summary>La référence historique de diffusion instantanée est exprimée en logarithme décimal.</summary>
TEST(TrackAnalysisTests, InstantDiffusion)
{
	const auto Tracks = LoadTracksData(true);
	const analysis::TrackAnalysis Analysis(4, true, 1);
	auto expected = LoadCsv(InputPath / "ref/tracking2-InstantD-True.csv");
	for (auto& row : expected) { for (size_t i = 1; i < row.size(); ++i) { row[i] = std::pow(10.0, row[i]); } }
	const auto Results = Analysis.Compute(Tracks.GetTracks());
	ExpectAnalysisNear(Results.instantDiffusion, expected);
}

/// <summary>Un linéaire initial trop long n'empêche pas les fits globaux sur les écarts disponibles.</summary>
TEST(TrackAnalysisTests, KeepsGlobalFitsWithoutInitialFit)
{
	const auto Tracks  = LoadTracksData(false);
	const auto Results = analysis::TrackAnalysis(6, false, 1).Compute(Tracks.GetTracks());
	ASSERT_EQ(Results.fits.size(), 1);
	const auto& Fit = Results.fits.front();
	EXPECT_FALSE(Fit.initial.has_value());
	EXPECT_TRUE(Fit.linear.has_value());
	EXPECT_TRUE(Fit.power.has_value());
	EXPECT_TRUE(Fit.exponential.has_value());
}

/// <summary>Convertit tau en secondes et ne renseigne le rayon circulaire qu'en 2D.</summary>
TEST(TrackAnalysisTests, ExponentialTimeStepAndCircularRadius)
{
	Track track;
	// Deux groupes stationnaires successifs donnent un MSD de 1 µm² à partir d'un écart de huit plans.
	for (size_t i = 0; i < 16; ++i) {
		const Vec3D Position{.x = i < 8 ? 0.0 : 1.0, .y = 0, .z = 0};
		track.points.emplace_back(i + 1, i + 1, Position, Position, 1, 1);
	}
	const std::vector<Track> Input{track};
	const auto UnitStep = analysis::TrackAnalysis(4, false, 1).Compute(Input);
	const auto ShortStep = analysis::TrackAnalysis(4, false, 0.05).Compute(Input);
	const auto Spatial = analysis::TrackAnalysis(4, true, 0.05).Compute(Input);
	ASSERT_TRUE(UnitStep.fits[0].exponential.has_value());
	ASSERT_TRUE(ShortStep.fits[0].exponential.has_value());
	ASSERT_TRUE(Spatial.fits[0].exponential.has_value());
	const auto& Fit = *ShortStep.fits[0].exponential;
	EXPECT_DOUBLE_EQ(Fit[1], (*UnitStep.fits[0].exponential)[1] * 0.05);
	EXPECT_GT(Fit[0], Fit[2]);
	EXPECT_DOUBLE_EQ(Fit[3], std::sqrt(Fit[0] - Fit[2]));
	EXPECT_GE(Fit.back(), 0);
	EXPECT_DOUBLE_EQ((*Spatial.fits[0].exponential)[3], -1);
	EXPECT_GE(Spatial.fits[0].exponential->back(), 0);
}

/// <summary>Signale un tau antérieur au premier MSD valide, même lorsque celui-ci est à deux plans.</summary>
TEST(TrackAnalysisTests, RejectsExponentialRadiusWhenTauPrecedesFirstValidLag)
{
	constexpr std::array X{0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
	std::vector<Track> tracks{{1, {}}, {2, {}}};
	for (size_t i = 0; i < X.size(); ++i) {
		const Vec3D Position{.x = X[i], .y = 0, .z = 0};
		tracks[0].points.emplace_back(i + 1, i + 1, Position, Position, 1, 1);
		tracks[1].points.emplace_back(i + 1, (2 * i) + 1, Position, Position, 1, 1);
	}
	constexpr double TimeStep = 0.05;
	const auto Results        = analysis::TrackAnalysis(4, false, TimeStep).Compute(tracks);
	const auto& Regular = Results.fits[0];
	const auto& Gapped = Results.fits[1];
	ASSERT_TRUE(Regular.initial.has_value());
	ASSERT_TRUE(Regular.linear.has_value());
	ASSERT_TRUE(Regular.power.has_value());
	ASSERT_TRUE(Gapped.linear.has_value());
	ASSERT_TRUE(Regular.exponential.has_value());
	ASSERT_TRUE(Gapped.exponential.has_value());

	EXPECT_GE(Results.msd[0][0], 0);
	EXPECT_DOUBLE_EQ(Results.msd[1][0], -1);
	EXPECT_GE(Results.msd[1][1], 0);
	EXPECT_LT((*Regular.exponential)[1], TimeStep);
	// Ce tau est supérieur au pas de temps, mais inférieur au premier écart exploitable de deux plans.
	EXPECT_GT((*Gapped.exponential)[1], TimeStep);
	EXPECT_LT((*Gapped.exponential)[1], 2 * TimeStep);
	EXPECT_DOUBLE_EQ((*Regular.exponential)[3], -1);
	EXPECT_DOUBLE_EQ(Regular.exponential->back(), -1);
	EXPECT_DOUBLE_EQ((*Gapped.exponential)[3], -1);
	EXPECT_DOUBLE_EQ(Gapped.exponential->back(), -1);
}

/// <summary>Signale un tau qui dépasse le dernier MSD valide et conserve les autres ajustements.</summary>
TEST(TrackAnalysisTests, RejectsExponentialWhenTauExceedsLastValidLag)
{
	constexpr double TimeStep = 0.05;
	const auto Tracks         = LoadTracksData(false);
	const auto Results        = analysis::TrackAnalysis(4, false, TimeStep).Compute(Tracks.GetTracks());
	ASSERT_EQ(Results.fits.size(), 1);
	const auto& Fit = Results.fits.front();
	ASSERT_TRUE(Fit.initial.has_value());
	ASSERT_TRUE(Fit.linear.has_value());
	ASSERT_TRUE(Fit.power.has_value());
	ASSERT_TRUE(Fit.exponential.has_value());
	const auto& Exponential = *Fit.exponential;
	const auto& MSD         = Results.msd.front();
	ASSERT_FALSE(MSD.empty());
	EXPECT_GE(MSD.back(), 0);
	EXPECT_TRUE(std::isfinite(Exponential[0]));
	EXPECT_GT(Exponential[1], static_cast<double>(MSD.size()) * TimeStep);
	EXPECT_TRUE(std::isfinite(Exponential[2]));
	EXPECT_DOUBLE_EQ(Exponential[3], -1);
	EXPECT_DOUBLE_EQ(Exponential.back(), -1);
}

/// <summary>Vérifie les paramètres simulés sur le MSD moyen des trois ensembles de trajectoires 2D.</summary>
TEST(TrackAnalysisTests, RecoversSyntheticTrackMetrics)
{
	constexpr double TimeStep = 0.05; // Secondes entre deux détections, coordonnées en µm à 1 µm/pixel.
	constexpr std::array Cases{
		std::pair{fit_mode::linear, "track-analysis-linear.csv"},
		std::pair{fit_mode::power, "track-analysis-power.csv"},
		std::pair{fit_mode::exponential, "track-analysis-exponential.csv"},
	};
	for (const auto& [Mode, Name] : Cases) {
		SCOPED_TRACE(Name);
		const auto Rows  = LoadCsv(InputPath / Name);
		const auto Input = FlattenTrackRows(Rows);
		Tracks tracks;
		tracks.LoadTracks(Input.data(), Rows.size(), 1);
		const auto& Tracks = tracks.GetTracks();
		ASSERT_EQ(Tracks.size(), 10);
		const auto Results = analysis::TrackAnalysis(4, false, TimeStep).Compute(Tracks);
		std::vector<double> mean(99, 0);
		for (size_t i = 0; i < Tracks.size(); ++i) {
			ASSERT_EQ(Tracks[i].points.size(), 100);
			ASSERT_EQ(Results.msd[i].size(), mean.size());
			for (size_t k = 0; k < mean.size(); ++k) { mean[k] += Results.msd[i][k]; }
		}
		for (double& value : mean) { value /= static_cast<double>(Tracks.size()); }
		Fit fit(Mode, mean.size());
		const double Score = fit.Compute(mean);
		ASSERT_GE(Score, 0);
		const auto Params = fit.GetP();
		switch (Mode) {
			case fit_mode::linear: {
				// Diffusion libre 2D : MSD(k) = 4D × k × Δt en moyenne.
				EXPECT_NEAR(Params[0] / (4 * TimeStep), 0.02, 0.004);
				break;
			}
			case fit_mode::power: {
				// À vitesse constante, MSD(k) = (v × Δt)^2 × k^2.
				constexpr double Step = 0.2 * TimeStep;
				EXPECT_NEAR(Params[0], 2, 1e-8);
				EXPECT_NEAR(Params[1], Step * Step, 1e-10);
				EXPECT_NEAR(Params[2], 0, 1e-10);
				EXPECT_NEAR(Score, 1, 1e-10);
				break;
			}
			case fit_mode::exponential: {
				// Le plateau du disque de rayon 0,5 µm vaut R². Le rayon ajusté utilise la montée A-B.
				constexpr double Radius = 0.5;
				EXPECT_NEAR(Params[0], Radius * Radius, 0.04);
				EXPECT_GE(Params[1], 1); // Le premier écart observé est à un plan.
				EXPECT_LE(Params[1], static_cast<double>(mean.size()));
				ASSERT_GT(Params[0], Params[2]);
				EXPECT_NEAR(std::sqrt(Params[0] - Params[2]), Radius, 0.04);
				break;
			}
		}
	}
}

/// <summary>Les analyses d'un objet sans trajectoire donnent des tableaux vides.</summary>
TEST(TrackAnalysisTests, AnalysisEmptyState)
{
	const Tracks Tracks;
	const analysis::TrackAnalysis Analysis(4);
	const auto Results = Analysis.Compute(Tracks.GetTracks());
	EXPECT_TRUE(Results.msd.empty());
	EXPECT_TRUE(Results.instantDiffusion.empty());
	EXPECT_TRUE(Results.fits.empty());
}
} // namespace palm_tracer::tracking
