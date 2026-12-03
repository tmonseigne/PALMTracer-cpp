#include "TestUtils.hpp"
#include "tracking/Fit.hpp"
#include "tracking/TrackAnalysis.hpp"
#include "tracking/Tracks.hpp"

#include <array>
#include <cmath>
#include <limits>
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

/// <summary>Construit deux groupes stationnaires successifs avec un MSD qui atteint un plateau.</summary>
Track MakePlateauTrack()
{
	Track track;
	for (size_t i = 0; i < 16; ++i) {
		const Vec3D Position{.x = i < 8 ? 0.0 : 1.0, .y = 0, .z = 0};
		track.points.emplace_back(i + 1, i + 1, Position, Position, 1, 1);
	}
	return track;
}

/// <summary>Compare les mesures internes au CSV, dont la première colonne contient l'identifiant écrit par la DLL.</summary>
void ExpectAnalysisNear(const Table& actual, Table expected, const double absolute = 1e-5, const double relative = 0.0)
{
	for (auto& row : expected) { if (!row.empty()) { row.erase(row.begin()); } }
	ExpectTableNear(actual, expected, absolute, relative);
}

/// <summary>Récupère une série de chaque trajectoire pour la comparer aux lignes de référence.</summary>
Table CollectSeries(const std::vector<analysis::TrackAnalysis::Result>& results,
                    std::vector<double> analysis::TrackAnalysis::Result::* series)
{
	Table rows;
	rows.reserve(results.size());
	for (const auto& result : results) { rows.push_back(result.*series); }
	return rows;
}

/// <summary>Compare le bloc initial et un modèle global à une référence CSV historique.</summary>
template <size_t N>
void ExpectFitNear(const std::vector<analysis::TrackAnalysis::Result>& results, const Table& expected,
                   std::optional<std::array<double, N>> analysis::TrackAnalysis::FitResults::* model,
                   const double relative)
{
	Table actual;
	for (const auto& result : results) {
		const auto& fit   = result.fits;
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

/// <summary>Vérifie tous les lags et les valeurs manquantes de trajectoires discontinues.</summary>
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
	ExpectAnalysisNear(CollectSeries(Results, &analysis::TrackAnalysis::Result::msd), Ref);
}

/// <summary>Compare tous les lags MSD aux références 2D et 3D.</summary>
TEST_P(TrackAnalysisDimensionTests, MSD)
{
	const auto Tracks  = LoadTracksData(GetParam());
	const auto Results = analysis::TrackAnalysis{}.Compute(Tracks.GetTracks());
	ExpectAnalysisNear(CollectSeries(Results, &analysis::TrackAnalysis::Result::msd),
	                   LoadCsv(InputPath / "ref" / (GetParam() ? "tracking2-MSD-True.csv" : "tracking2-MSD-False.csv")));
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
	ExpectAnalysisNear(CollectSeries(Results, &analysis::TrackAnalysis::Result::instantDiffusion), expected);
}

/// <summary>La vitesse utilise uniquement le déplacement net entre les extrémités de la fenêtre.</summary>
TEST(TrackAnalysisTests, InstantSpeedUsesNetDisplacement)
{
	constexpr std::array Positions{Vec3D{.x = 0, .y = 0, .z = 0}, Vec3D{.x = 3, .y = 0, .z = 0},
	                               Vec3D{.x = 3, .y = 4, .z = 0}, Vec3D{.x = 0, .y = 4, .z = 0},
	                               Vec3D{.x = 0, .y = 0, .z = 0}, Vec3D{.x = 3, .y = 4, .z = 0}};
	Track track;
	for (size_t i = 0; i < Positions.size(); ++i) {
		track.points.emplace_back(i + 1, i + 1, Positions[i], Positions[i], 1, 1);
	}

	const auto Result = analysis::TrackAnalysis(4, false, 0.5).Compute(track);
	// La première fenêtre revient à son point de départ. La seconde parcourt 4 µm nets en 4 plans, soit 2 s.
	EXPECT_EQ(Result.instantSpeed, (std::vector<double>{0, 2}));
}

/// <summary>Les trous gardent leur case et la diffusion peut être calculée sans détection au plan de fin.</summary>
TEST(TrackAnalysisTests, InstantMetricsUsePlaneWindows)
{
	constexpr std::array<size_t, 5> Planes{10, 11, 12, 16, 20};
	Track track;
	for (const size_t plane : Planes) {
		const Vec3D Position{.x = static_cast<double>(plane - 10), .y = 0, .z = 0};
		track.points.emplace_back(plane, plane, Position, Position, 1, 1);
	}

	const auto Result = analysis::TrackAnalysis(4, false, 0.5).Compute(track);
	// Les fenêtres commencent aux plans 10 à 16. Les plans 13, 14 et 15 ne contiennent aucune détection.
	EXPECT_EQ(Result.instantSpeed, (std::vector<double>{-1, -1, 2, -1, -1, -1, 2}));
	// De 10 à 14, les MSD des écarts 1 et 2 valent 1 et 4. La pente de 3 donne D = 3 / (4 × 0,5).
	const Table Actual{Result.instantDiffusion};
	ExpectTableNear(Actual, {{1.5, -1, -1, -1, -1, -1, -1}}, 1e-5);
}

/// <summary>Un linéaire initial trop long n'empêche pas les fits globaux sur les écarts disponibles.</summary>
TEST(TrackAnalysisTests, KeepsGlobalFitsWithoutInitialFit)
{
	const auto Track = MakePlateauTrack();
	const auto Result = analysis::TrackAnalysis(Track.points.size(), false, 1).Compute(Track);
	const auto& Fit   = Result.fits;
	EXPECT_FALSE(Fit.initial.has_value());
	EXPECT_TRUE(Fit.linear.has_value());
	EXPECT_TRUE(Fit.power.has_value());
	EXPECT_TRUE(Fit.exponential.has_value());
}

/// <summary>Convertit tau en secondes et ne renseigne le rayon circulaire qu'en 2D.</summary>
TEST(TrackAnalysisTests, ExponentialTimeStepAndCircularRadius)
{
	const auto Track = MakePlateauTrack();
	const auto UnitStep  = analysis::TrackAnalysis(4, false, 1).Compute(Track);
	const auto ShortStep = analysis::TrackAnalysis(4, false, 0.05).Compute(Track);
	const auto Spatial   = analysis::TrackAnalysis(4, true, 0.05).Compute(Track);
	ASSERT_TRUE(UnitStep.fits.exponential.has_value());
	ASSERT_TRUE(ShortStep.fits.exponential.has_value());
	ASSERT_TRUE(Spatial.fits.exponential.has_value());
	const auto& Fit = *ShortStep.fits.exponential;
	EXPECT_DOUBLE_EQ(Fit[1], (*UnitStep.fits.exponential)[1] * 0.05);
	EXPECT_GT(Fit[0], Fit[2]);
	EXPECT_DOUBLE_EQ(Fit[3], std::sqrt(Fit[0] - Fit[2]));
	EXPECT_GE(Fit.back(), 0);
	EXPECT_DOUBLE_EQ((*Spatial.fits.exponential)[3], -1);
	EXPECT_GE(Spatial.fits.exponential->back(), 0);
}

/// <summary>Retire des écarts de plans aux fits globaux sans décompter les seuls MSD valides.</summary>
TEST(TrackAnalysisTests, ExcludesLargestLagsOnlyFromGlobalFits)
{
	constexpr std::array<size_t, 7> Planes{1, 2, 3, 4, 5, 6, 20};
	Track track;
	for (const size_t plane : Planes) {
		const Vec3D Position{.x = static_cast<double>(plane - 1), .y = 0, .z = 0};
		track.points.emplace_back(plane, plane, Position, Position, 1, 1);
	}

	const auto Full    = analysis::TrackAnalysis(4, false, 1).Compute(track);
	const auto Trimmed = analysis::TrackAnalysis(4, false, 1, 8).Compute(track);
	ASSERT_EQ(Trimmed.msd.size(), 19);
	EXPECT_EQ(Trimmed.msd, Full.msd);
	EXPECT_EQ(Trimmed.instantDiffusion, Full.instantDiffusion);
	EXPECT_EQ(Trimmed.instantSpeed, Full.instantSpeed);
	ASSERT_TRUE(Full.fits.initial.has_value());
	EXPECT_EQ(Trimmed.fits.initial, Full.fits.initial);
	EXPECT_DOUBLE_EQ(Trimmed.msd[10], -1);
	ASSERT_TRUE(Trimmed.fits.linear.has_value());
	ASSERT_TRUE(Trimmed.fits.power.has_value());
	// Après coupure à 11 plans, seuls les écarts 1 à 5 ont des paires.
	// La droite ajustée à k² sur ces cinq écarts a une pente de 6, soit D = 6 / 4.
	EXPECT_NEAR((*Trimmed.fits.linear)[0], 1.5, 1e-5);
	EXPECT_NEAR((*Trimmed.fits.power)[0], 2, 1e-5);
	EXPECT_NEAR((*Trimmed.fits.power)[1], 1, 1e-5);
}

/// <summary>Conserve le MSD et les analyses locales si la coupure retire toute la plage globale.</summary>
TEST(TrackAnalysisTests, LeavesGlobalFitsAbsentWhenAllLagsAreExcluded)
{
	const auto Track   = MakePlateauTrack();
	const auto Full    = analysis::TrackAnalysis(4, false, 1).Compute(Track);
	const auto Trimmed = analysis::TrackAnalysis(4, false, 1, Track.points.size()).Compute(Track);
	ASSERT_TRUE(Full.fits.initial.has_value());
	EXPECT_EQ(Trimmed.msd, Full.msd);
	EXPECT_EQ(Trimmed.instantDiffusion, Full.instantDiffusion);
	EXPECT_EQ(Trimmed.instantSpeed, Full.instantSpeed);
	EXPECT_EQ(Trimmed.fits.initial, Full.fits.initial);
	EXPECT_FALSE(Trimmed.fits.linear.has_value());
	EXPECT_FALSE(Trimmed.fits.power.has_value());
	EXPECT_FALSE(Trimmed.fits.exponential.has_value());
}

/// <summary>Évalue tau sur la plage effectivement conservée pour l’ajustement exponentiel.</summary>
TEST(TrackAnalysisTests, RejectsExponentialFitOnTrimmedConfinementTrack)
{
	auto rows = LoadCsv(InputPath / "track-analysis-exponential.csv");
	ASSERT_GE(rows.size(), 100);
	rows.resize(100); // Première trajectoire, utilisée dans la comparaison avec quatre écarts exclus.
	const auto Input = FlattenTrackRows(rows);
	Tracks tracks;
	tracks.LoadTracks(Input.data(), rows.size(), 1);
	const auto& Track = tracks.GetTracks().front();
	const auto Full = analysis::TrackAnalysis(4, false, 0.05).Compute(Track);
	const auto Trimmed = analysis::TrackAnalysis(4, false, 0.05, 4).Compute(Track);
	ASSERT_TRUE(Full.fits.exponential.has_value());
	EXPECT_FALSE(Trimmed.fits.exponential.has_value());
	EXPECT_TRUE(Trimmed.fits.linear.has_value());
	EXPECT_TRUE(Trimmed.fits.power.has_value());
}

/// <summary>Signale un tau antérieur au premier MSD valide, même lorsque celui-ci est à deux plans.</summary>
TEST(TrackAnalysisTests, RejectsExponentialWhenTauPrecedesFirstValidLag)
{
	constexpr std::array X{0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
	std::vector<Track> tracks{{1, {}}, {2, {}}};
	for (size_t i = 0; i < X.size(); ++i) {
		const Vec3D Position{.x = X[i], .y = 0, .z = 0};
		tracks[0].points.emplace_back(i + 1, i + 1, Position, Position, 1, 1);
		tracks[1].points.emplace_back(i + 1, 2 * i + 1, Position, Position, 1, 1);
	}
	constexpr double TimeStep = 0.05;
	const auto Results        = analysis::TrackAnalysis(4, false, TimeStep).Compute(tracks);
	const auto& Regular       = Results[0].fits;
	const auto& Gapped        = Results[1].fits;
	ASSERT_TRUE(Regular.initial.has_value());
	ASSERT_TRUE(Regular.linear.has_value());
	ASSERT_TRUE(Regular.power.has_value());
	ASSERT_TRUE(Gapped.linear.has_value());
	EXPECT_FALSE(Regular.exponential.has_value());
	EXPECT_FALSE(Gapped.exponential.has_value());

	const auto& RegularMSD = Results[0].msd;
	const auto& GappedMSD  = Results[1].msd;
	EXPECT_GE(RegularMSD[0], 0);
	EXPECT_DOUBLE_EQ(GappedMSD[0], -1);
	EXPECT_GE(GappedMSD[1], 0);
	Fit regularFit(fit_mode::exponential, RegularMSD.size());
	ASSERT_GE(regularFit.Compute(RegularMSD), 0);
	EXPECT_LT(regularFit.GetP()[1], 1);
	// Le tau brut est supérieur à un plan, mais précède le premier MSD observé à deux plans.
	Fit gappedFit(fit_mode::exponential, GappedMSD.size());
	ASSERT_GE(gappedFit.Compute(GappedMSD), 0);
	const double TauInPlanes = gappedFit.GetP()[1];
	EXPECT_GT(TauInPlanes, 1);
	EXPECT_LT(TauInPlanes, 2);
}

/// <summary>Signale un tau qui dépasse le dernier MSD valide et conserve les autres ajustements.</summary>
TEST(TrackAnalysisTests, RejectsExponentialWhenTauExceedsLastValidLag)
{
	constexpr double TimeStep = 0.05;
	const auto Tracks         = LoadTracksData(false);
	ASSERT_EQ(Tracks.GetTracks().size(), 1);
	const auto Result = analysis::TrackAnalysis(4, false, TimeStep).Compute(Tracks.GetTracks().front());
	const auto& Fits  = Result.fits;
	ASSERT_TRUE(Fits.initial.has_value());
	ASSERT_TRUE(Fits.linear.has_value());
	ASSERT_TRUE(Fits.power.has_value());
	EXPECT_FALSE(Fits.exponential.has_value());
	const auto& MSD = Result.msd;
	ASSERT_FALSE(MSD.empty());
	EXPECT_GE(MSD.back(), 0);
	Fit unconstrained(fit_mode::exponential, MSD.size());
	ASSERT_GE(unconstrained.Compute(MSD), 0);
	EXPECT_GT(unconstrained.GetP()[1], static_cast<double>(MSD.size()));
}

/// <summary>Écarte les blocs dont une conversion physique déborde malgré un MSD fini.</summary>
TEST(TrackAnalysisTests, RejectsNonFiniteFitMetrics)
{
	Track track;
	for (size_t i = 0; i < 6; ++i) {
		const Vec3D Position{.x = 10.0 * static_cast<double>(i), .y = 0, .z = 0};
		track.points.emplace_back(i + 1, i + 1, Position, Position, 1, 1);
	}
	constexpr double TimeStep = std::numeric_limits<double>::min();
	const auto Result = analysis::TrackAnalysis(4, false, TimeStep).Compute(track);
	ASSERT_EQ(Result.msd.size(), 5);
	EXPECT_TRUE(std::isfinite(Result.msd.back()));
	EXPECT_FALSE(Result.fits.initial.has_value());
	EXPECT_FALSE(Result.fits.linear.has_value());
	EXPECT_FALSE(Result.fits.power.has_value());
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
			ASSERT_EQ(Results[i].msd.size(), mean.size());
			for (size_t k = 0; k < mean.size(); ++k) { mean[k] += Results[i].msd[k]; }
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

/// <summary>Un lot sans trajectoire produit une liste de résultats vide.</summary>
TEST(TrackAnalysisTests, AnalysisEmptyState)
{
	const Tracks Tracks;
	const analysis::TrackAnalysis Analysis(4);
	const auto Results = Analysis.Compute(Tracks.GetTracks());
	EXPECT_TRUE(Results.empty());
}
} // namespace palm_tracer::tracking
