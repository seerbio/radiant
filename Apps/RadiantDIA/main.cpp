//
// Created by Drucifer on 12/31/2021.
//

#include "src/CommandLineParser.h"
#include "CommandLineParserUtils.h"
#include "Error.h"
#include "PythiaParameterReader.h"
#include "PythiaDIAFFWorkflow.h"
#include "StringUtils.h"

#include <QCoreApplication>
#include <QElapsedTimer>
#include <QtConcurrent>
#include <QThreadPool>

using namespace Error;


int main(int argc, char *argv[]) {

    ERR_INIT

    QElapsedTimer et;
    et.start();

    QCoreApplication app(argc, argv);
    CommandLineParser parser;

    if (!parser.validateArguments(QCoreApplication::arguments())) {
        return 1;
    }

    const CommandLineParser::CliParameters &cliParameters = parser.getCliParams();

    if (!cliParameters.thermoRawReaderPath.isEmpty()) {
        qputenv("RADIANT_THERMO_RAW_READER", cliParameters.thermoRawReaderPath.toUtf8());
    }

    const QString &fragLibPath = cliParameters.fragLibFilePath;
    const QString &fastaFilePath = cliParameters.fastaFilePath;
    const QString &pythiaParamsFilePath = cliParameters.pythiaParametersFilePath;
    const QString &msDataFile = cliParameters.msDataFile;
    const QString &outputFolderPath = cliParameters.outputFolderPath;

    PythiaParameters pythiaParameters;
    e = PythiaParameterReader::buildPythiaParameters(
            pythiaParamsFilePath,
            &pythiaParameters
            );
    if (e != eNoError) {
        qDebug() << "Error reading pythia parameters";
        return 1;
    }

    // QtConcurrent map/mapped calls throughout the workflow (including library
    // loading) share this pool. Limit workers independently of chunk sizing.
    QThreadPool::globalInstance()->setMaxThreadCount(pythiaParameters.threadCount);

    PythiaDIAFFWorkflow pythiaDiaFFWorkflow;
    e = pythiaDiaFFWorkflow.init(
            pythiaParameters,
            fragLibPath,
            fastaFilePath,
            outputFolderPath
    );
    if (e != eNoError) {
        qDebug() << "Error initializing Pythia Workflow Libraries";
        return 1;
    }

    e = pythiaDiaFFWorkflow.processFile(msDataFile);
    if (e != eNoError) {
        qDebug() << msDataFile << "Did not run completely";
        return 1;
    }

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "PSMing done in" << et.elapsed() << "mSec";

    return 0;
}
