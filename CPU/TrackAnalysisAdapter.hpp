///-------------------------------------------------------------------------------------------------
/// \file TrackAnalysisAdapter.hpp
/// <summary>Adaptation des buffers DLL pour l’analyse des trajectoires.</summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 21/10/2026.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///-------------------------------------------------------------------------------------------------
#pragma once

#include <cstdint>

namespace palm_tracer::cpu {
/// <summary>Charge les trajectoires, lance l'analyse et sérialise les tableaux demandés par l'appelant.</summary>
/// <param name="input">Tableau contigu de trajectoires au format historique à huit colonnes.</param>
/// <param name="outputMSD">Tampon du MSD, ignoré si <paramref name="isMSD"/> est faux.</param>
/// <param name="outputInd">Tampon de diffusion instantanée, ignoré si <paramref name="isInd"/> est faux.</param>
/// <param name="outputFit">Sortie irrégulière des métriques ; ignorée si le mode vaut zéro.</param>
/// <param name="nRow">Nombre de localisations dans l’entrée.</param>
/// <param name="isMSD">Active l'écriture du tableau des déplacements quadratiques moyens.</param>
/// <param name="isInd">Active l'écriture du tableau de diffusion instantanée.</param>
/// <param name="is3D">Active les conventions de diffusion tridimensionnelle.</param>
/// <param name="pixelSize">Échelle des coordonnées XY en unités physiques par pixel.</param>
/// <param name="timeStep">Pas de temps entre deux plans consécutifs, en secondes.</param>
/// <param name="fitMode">Zéro désactive l'écriture du tableau. Deux sélectionne la puissance, trois l'exponentielle, sinon le modèle est linéaire.</param>
/// <param name="fitParams">Paramètres empruntés ; le premier élément contient la longueur d’ajustement.</param>
/// <returns>Vrai lorsque l’exécution se termine normalement.</returns>
/// <remarks>Les tampons activés doivent être suffisamment grands pour leurs résultats et la sentinelle finale.
/// La classe d'analyse calcule les trois modèles en un seul appel. L'adaptateur transmet le modèle sélectionné au format historique.
/// L’initialisation globale d’OpenMP reste à la charge de l’export DLL.</remarks>
bool AnalyzeTracks(const double* input, double* outputMSD, double* outputInd, double* outputFit, uint64_t nRow,
                   bool isMSD, bool isInd, bool is3D,
                   double pixelSize, double timeStep, uint64_t fitMode, const double* fitParams);
} // namespace palm_tracer::cpu
