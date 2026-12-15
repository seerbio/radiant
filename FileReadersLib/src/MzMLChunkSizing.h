#pragma once

#include "ParallelUtils.h"

namespace MzMLChunkSizing {

// Retain the old overlap size as a conservative minimum useful chunk size.
constexpr qint64 minimumChunkBytes = 1024 * 500;

inline int chunkCount(qint64 fileSize, int oversubscription = 1) {
    // File size and the configured pool budget fully determine partitioning.
    const qint64 usefulChunks = std::max<qint64>(1, fileSize / minimumChunkBytes);
    const qint64 targetChunks = static_cast<qint64>(std::max(1, oversubscription))
                              * ParallelUtils::globalThreadPoolThreadCount();
    return static_cast<int>(std::min<qint64>(usefulChunks, targetChunks));
}

inline QVector<QPair<size_t, size_t>> ranges(const char *data, size_t fileSize, int oversubscription = 1) {
    QVector<QPair<size_t, size_t>> result;
    if (fileSize == 0) return result;
    const int count = chunkCount(static_cast<qint64>(fileSize), oversubscription);
    const size_t nominalSize = fileSize / count;
    size_t start = 0;
    // Match the same literal prefix as both line-oriented readers. Supporting
    // tabs or multiline opening tags requires a separate parser change.
    constexpr char marker[] = "<spectrum ";
    for (int i = 1; i < count; ++i) {
        const size_t nominal = i * nominalSize;
        if (nominal <= start) continue;
        const char *boundary = std::search(data + nominal, data + fileSize,
                                          marker, marker + sizeof(marker) - 1);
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
