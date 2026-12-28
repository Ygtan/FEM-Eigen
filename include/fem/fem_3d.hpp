#pragma once

// 3D 线性内核 umbrella：2026-12-28 起拆分为下列主题头文件，
// 本文件仅按依赖顺序聚合，包含方（#include "fem_3d.hpp"）零改动。
#include "fem_3d_model.hpp"  // 模型/单元刚度/索垂度/剪切/释放/蠕变/自由度映射
#include "fem_3d_solve.hpp"  // 装配与求解/诊断/一致节点荷载(FEF)
#include "fem_3d_modal.hpp"  // 3D 模态与屈曲
#include "fem_3d_stages.hpp"  // 施工阶段（正拆）与倒拆
#include "fem_3d_live.hpp"  // 车道扫描/影响面/切线刚度影响线扫描
#include "fem_3d_input.hpp"  // 输入文件读取（含受限四则表达式求值器）
