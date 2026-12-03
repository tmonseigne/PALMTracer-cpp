#include "TestUtils.hpp"
#include "../CPU/TrackAnalysisAdapter.hpp"

#include "tracking/TrackAnalysis.hpp"
#include "tracking/Tracks.hpp"

#include <array>
#include <span>
#include <tuple>

namespace palm_tracer::cpu {
namespace {
constexpr double GUARD = -12345.0; ///< Valeur protégeant les bornes des sorties.

/// <summary>Décode les lignes irrégulières dans les limites du tampon fourni.</summary>
Table Decode(const std::span<const double> buffer)
{
	Table result;
	size_t offset = 0;
	while (offset < buffer.size() && buffer[offset] >= 0) {
		const auto Length = static_cast<size_t>(buffer[offset++]);
		if (Length > buffer.size() - offset) {
			ADD_FAILURE() << "Variable-length row exceeds the buffer";
			return {};
		}
		result.emplace_back(buffer.begin() + static_cast<ptrdiff_t>(offset), buffer.begin() + static_cast<ptrdiff_t>(offset + Length));
		offset += Length;
	}
	EXPECT_LT(offset, buffer.size());
	if (offset < buffer.size()) { EXPECT_DOUBLE_EQ(buffer[offset], -1.0); }
	return result;
}

/// <summary>Combinaisons indépendantes des analyses activables sans fit global.</summary>
class AnalysisSelectionTests : public testing::TestWithParam<std::tuple<bool, bool>> { };

/// <summary>Compare le tableau commun avec et sans résultat du linéaire initial.</summary>
class CombinedFitRowsTests : public testing::TestWithParam<size_t> { };
} // namespace

/// <summary>Vérifie la sélection des sorties, les trous temporels et une diffusion calculable analytiquement.</summary>
TEST_P(AnalysisSelectionTests, SelectsOutputsAndPreservesAnalyticalValues)
{
	const auto [MSD, Instant] = GetParam();
	const std::vector<double> Input{
		7, 1, 1, 0, 0, 0, 1, 1,
		7, 3, 2, 2, 0, 0, 1, 1,
		11, 1, 3, 0, 0, 0, 1, 1,
		11, 2, 4, 1, 0, 0, 1, 1,
		11, 3, 5, 2, 0, 0, 1, 1,
		11, 4, 6, 3, 0, 0, 1, 1,
		11, 5, 7, 4, 0, 0, 1, 1,
	};
	constexpr std::array Params{4.0};
	std::vector<double> msd(13, GUARD);
	std::vector<double> instant(6, GUARD);
	ASSERT_TRUE(AnalyzeTracks(Input.data(), MSD ? msd.data() + 1 : nullptr, Instant ? instant.data() + 1 : nullptr,
		nullptr, 7, MSD, Instant, false, 1.0, 1.0, 0, Params.data()));
	if (MSD) { ExpectTableNear(Decode(std::span(msd).subspan(1, 11)), {{7, -1, 4}, {11, 1, 4, 9, 16}}, 1e-12); }
	if (Instant) {
		// La régression des MSD 1, 4, 9, 16 sur les lags 1 à 4 a une pente de 5 ; D = 5 / (4 × 1).
		ExpectTableNear(Decode(std::span(instant).subspan(1, 4)), {{11, 1.25}}, 1e-5);
	}
	EXPECT_DOUBLE_EQ(msd.front(), GUARD);
	EXPECT_DOUBLE_EQ(msd.back(), GUARD);
	EXPECT_DOUBLE_EQ(instant.front(), GUARD);
	EXPECT_DOUBLE_EQ(instant.back(), GUARD);
}

INSTANTIATE_TEST_SUITE_P(, AnalysisSelectionTests, testing::Combine(testing::Bool(), testing::Bool()),
                           [](const testing::TestParamInfo<std::tuple<bool, bool>>& info) {
                           return std::string(std::get<0>(info.param) ? "MSD" : "NoMSD") + (std::get<1>(info.param) ? "Instant" : "NoInstant");
                           });

/// <summary>Vérifie l’ordre des quatre blocs, en gardant les lignes avec des fits partiellement ou totalement absents.</summary>
TEST_P(CombinedFitRowsTests, WritesCombinedFitRows)
{
	auto input = LoadCsv(InputPath / "tracking2.csv");
	for (auto& row : input) { row[5] = 0; }
	input.push_back({7, 8, 7, 0, 0, 0, 12, 1});
	const auto Values = Flatten(input, {0, 1, 2, 3, 4, 5, 6, 7});
	const auto FitLength = GetParam();
	const std::array Params{static_cast<double>(FitLength)};

	constexpr size_t ColumnCount = 18;
	constexpr size_t Capacity    = (2 * (1 + ColumnCount)) + 1;
	std::array<double, Capacity + 2> output{};
	output.fill(GUARD);
	ASSERT_TRUE(AnalyzeTracks(Values.data(), nullptr, nullptr, output.data() + 1, input.size(),
		false, false, false, 1.0, 1.0, 1, Params.data()));

	// Les calculs de TrackAnalysis servent de référence pour vérifier uniquement la sérialisation.
	tracking::Tracks tracks;
	tracks.LoadTracks(Values.data(), input.size(), 1);
	ASSERT_EQ(tracks.GetTracks().size(), 2);
	const auto Reference = tracking::analysis::TrackAnalysis(FitLength, false, 1).Compute(tracks.GetTracks().front());
	ASSERT_EQ(Reference.fits.initial.has_value(), FitLength == 4);
	ASSERT_TRUE(Reference.fits.linear.has_value());
	ASSERT_TRUE(Reference.fits.power.has_value());
	ASSERT_FALSE(Reference.fits.exponential.has_value());
	const auto& Fit = Reference.fits;
	std::vector<double> expected{1, 6, 21};
	if (Fit.initial) { expected.insert(expected.end(), Fit.initial->begin(), Fit.initial->end()); }
	else { expected.insert(expected.end(), 3, -1.0); }
	expected.insert(expected.end(), Fit.linear->begin(), Fit.linear->end());
	expected.insert(expected.end(), Fit.power->begin(), Fit.power->end());
	expected.insert(expected.end(), 5, -1.0);

	std::vector<double> shortTrack(ColumnCount, -1.0);
	shortTrack[0]     = 7;
	shortTrack[1]     = 1;
	shortTrack[2]     = 12;
	const auto Actual = Decode(std::span(output).subspan(1, Capacity));
	ASSERT_EQ(Actual.size(), 2);
	EXPECT_EQ(Actual[0], expected);
	EXPECT_EQ(Actual[1], shortTrack);
	EXPECT_DOUBLE_EQ(output.front(), GUARD);
	EXPECT_DOUBLE_EQ(output.back(), GUARD);
}

INSTANTIATE_TEST_SUITE_P(, CombinedFitRowsTests, testing::Values(size_t{4}, size_t{6}),
                           [](const testing::TestParamInfo<size_t>& info) { return info.param == 4 ? "WithInitial" : "WithoutInitial"; });

/// <summary>Une entrée vide écrit uniquement les sentinelles des trois sorties activées.</summary>
TEST(TrackAnalysisAdapterTests, WritesEmptySentinels)
{
	std::array msd{GUARD, GUARD, GUARD};
	std::array instant{GUARD, GUARD, GUARD};
	std::array fit{GUARD, GUARD, GUARD};
	constexpr std::array Params{4.0};
	ASSERT_TRUE(AnalyzeTracks(nullptr, msd.data() + 1, instant.data() + 1, fit.data() + 1, 0,
		true, true, true, 1.0, 1.0, 3, Params.data()));
	for (const auto& Output : {msd, instant, fit}) {
		EXPECT_DOUBLE_EQ(Output.front(), GUARD);
		EXPECT_DOUBLE_EQ(Output[1], -1.0);
		EXPECT_DOUBLE_EQ(Output.back(), GUARD);
	}
}
} // namespace palm_tracer::cpu
