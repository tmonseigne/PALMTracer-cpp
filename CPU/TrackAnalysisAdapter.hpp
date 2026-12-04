///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysisAdapter.hpp
/// <summary>Adaptation des buffers DLL pour l’analyse des trajectoires.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///
///-------------------------------------------------------------------------------------------------
#pragma once

#include <cstdint>

namespace palm_tracer::cpu {
/// <summary>Charge les trajectoires et écrit les quatre tableaux d'analyse en un seul appel.</summary>
/// <param name="input">Trajectoires au format à huit colonnes, avec les détections contiguës par trajectoire et ordonnées par plans strictement croissants.</param>
/// <param name="outputMSD">Tampon du MSD en µm², une valeur par écart de plans à partir de 1.</param>
/// <param name="outputInstantDiffusion">Tampon d'Instant D, en µm²/s.</param>
/// <param name="outputInstantSpeed">Tampon d'Instant V, en µm/s.</param>
/// <param name="outputFit">Tampon des fits avec une ligne par trajectoire.</param>
/// <param name="nRow">Nombre de détections dans l'entrée.</param>
/// <param name="is3D">Utilise le facteur de diffusion en trois dimensions. En 2D, Z doit être nul.</param>
/// <param name="pixelSize">Échelle des coordonnées XY en µm par pixel. Z arrive déjà en µm.</param>
/// <param name="timeStep">Pas de temps entre deux plans consécutifs, en secondes.</param>
/// <param name="fitLength">Nombre d'écarts du fit initial et écart en plans entre les deux bornes des fenêtres instantanées.</param>
/// <param name="lastToExclude">Nombre de grands écarts de plans retirés des fits globaux.</param>
/// <returns><c>false</c> si un tampon de sortie est nul ou si l'entrée est nulle avec des détections annoncées, <c>true</c> sinon.</returns>
/// <remarks>
/// Avec <c>S = dernier plan - premier plan</c>, réserver <c>S + 2</c> doubles par trajectoire avec au moins deux détections pour le MSD.
/// Pour chaque série instantanée, réserver <c>S - fitLength + 3</c> doubles par trajectoire avec au moins deux détections
/// si <c>0 &lt; fitLength &lt;= S</c>.
/// Les séries instantanées gardent une case par plan de départ, avec <c>-1</c> pour les mesures indisponibles.
/// Réserver 19 doubles par trajectoire pour les fits. La ligne contient son préfixe de longueur, l'identifiant, la longueur en plans,
/// l'intensité totale, puis les blocs initial, linéaire, puissance et exponentiel. Chaque bloc se termine par sa qualité.
/// Chaque tampon doit inclure un double supplémentaire pour la sentinelle finale <c>-1</c>.
/// </remarks>
bool AnalyzeTracks(const double* input, double* outputMSD, double* outputInstantDiffusion, double* outputInstantSpeed, double* outputFit,
                   uint64_t nRow, bool is3D, double pixelSize, double timeStep, uint64_t fitLength, uint64_t lastToExclude);
} // namespace palm_tracer::cpu
