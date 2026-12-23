#ifndef REGION_FILE_SEARCH_AIINIT_H
#define REGION_FILE_SEARCH_AIINIT_H

#include <TList.h>
#include <TString.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>

#include <vector>

namespace RegionFiles {

// 递归列出 directory 下名为 file_name 的文件的所在目录，与递归目录遍历的匹配结果一致。
inline void find_directories(const TString& directory, const char* file_name, std::vector<TString>& vec_directories) {
    TString root = directory;
    while (root.Length() > 1 && root.EndsWith("/"))
        root.Remove(root.Length() - 1, 1);
    if (gSystem->AccessPathName(root))
        return;
    TSystemDirectory dir(root, root);
    TList* entries = dir.GetListOfFiles();
    if (!entries)
        return;
    TIter next(entries);
    while (auto* entry = next()) {
        const TString name = entry->GetName();
        if (name == "." || name == "..")
            continue;
        const TString path = TString::Format("%s/%s", root.Data(), name.Data());
        if (entry->InheritsFrom(TSystemDirectory::Class()))
            find_directories(path, file_name, vec_directories);
        else if (name == file_name)
            vec_directories.push_back(root);
    }
}

// 计算 path 相对 base 的路径，分隔符为 /，按词法相对路径约定返回。
inline TString relative_path(const TString& base, const TString& path) {
    TString prefix = base;
    while (prefix.Length() > 1 && prefix.EndsWith("/"))
        prefix.Remove(prefix.Length() - 1, 1);
    if (path == prefix)
        return ".";
    const TString prefix_with_slash = prefix + "/";
    if (path.BeginsWith(prefix_with_slash))
        return TString(path.Data() + prefix_with_slash.Length());
    return path;
}

}  // namespace RegionFiles

#endif
