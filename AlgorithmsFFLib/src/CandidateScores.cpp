//
// Created by anichols on 10/20/23.
//

#include "CandidateScores.h"

#include "BiophysicalCalcs.h"


void CandidateScores::initFeaturesArray() {
    featuresArray = QVector<float>(FeaturesSize, 0.0f);
    featuresArray.reserve(FeaturesSize);
}

QVector<float> CandidateScores::selectFeaturesArrayFeatures(const QVector<Features> &enumFeatures) {
    return selectFeaturesArrayFeatures(featuresArray, enumFeatures);
}

QVector<float> CandidateScores::selectFeaturesArrayFeatures(
        const QVector<float> &featureArray,
        const QVector<Features> &enumFeatures
        ) {
    QVector<float> selectedFeatures(enumFeatures.size(), 0.0f);
    if (featureArray.isEmpty()) {
        return selectedFeatures;
    }

    for (int i = 0; i < enumFeatures.size(); i++) {
        selectedFeatures[i] = featureArray[enumFeatures.at(i)];
    }

    return selectedFeatures;

}

void CandidateScores::printFeatures(const QVector<Features> &featuresToPrint) {

    QVector<float> vec;
    for (const Features &f : featuresToPrint) {
        vec.push_back(featuresArray.isEmpty() ? 0.0f : featuresArray[f]);
    }
    qDebug() << vec;
}
