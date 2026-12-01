#pragma once

#include "ParallelUtils.h"

namespace MzMLChunkSizing {

// Retain the old overlap size as a conservative minimum useful chunk size.
constexpr qint64 minimumChunkBytes = 1024 * 500;

inline int chunkCount(qint64 fileSize) {
    // File size and the configured pool budget fully determine partitioning.
    const qint64 usefulChunks = std::max<qint64>(1, fileSize / minimumChunkBytes);
    return static_cast<int>(std::min<qint64>(
        usefulChunks, ParallelUtils::globalThreadPoolThreadCount()));
}

inline QVector<QPair<size_t, size_t>> ranges(const char *data, size_t fileSize) {
    QVector<QPair<size_t, size_t>> result;
    if (fileSize == 0) return result;
    const int count = chunkCount(static_cast<qint64>(fileSize));
    const size_t nominalSize = fileSize / count;
    size_t start = 0;
    // These readers recognize unprefixed mzML spectrum tags. Match the tag
    // name and XML whitespace, excluding spectrumList and closing tags.
    constexpr char marker[] = "<spectrum";
    for (int i = 1; i < count; ++i) {
        const size_t nominal = i * nominalSize;
        if (nominal <= start) continue;
        const char *boundary = data + nominal;
        for (;;) {
            boundary = std::search(boundary, data + fileSize, marker, marker + sizeof(marker) - 1);
            if (boundary == data + fileSize) break;
            const size_t afterTag = static_cast<size_t>(boundary - data) + sizeof(marker) - 1;
            if (afterTag < fileSize && (data[afterTag] == ' ' || data[afterTag] == '\t'
                || data[afterTag] == '\r' || data[afterTag] == '\n')) break;
            ++boundary;
        }
        const size_t end = static_cast<size_t>(boundary - data);
        if (end == fileSize) break;
        result.push_back({start, end});
        start = end;
    }
    // The final range includes the index used by lazy loading. Every byte is
    // covered once, and no spectrum needs an arbitrary overlap to fit.
    result.push_back({start, fileSize});
    return result;
}

}
