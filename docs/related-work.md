## Related Work

## Spatial interpolation and machine learning

Cloud cover interrupts the spatial coverage of Landsat land surface temperature (LST) maps. A local spatial approach estimates missing values from nearby observations made on the same date. Inverse-distance weighting (IDW), for example, gives more weight to observed pixels closer to the target. This approach is well suited to locations where surface temperature changes gradually. When a gap spans a sharp temperature transition or extends far from a valid observation, geographic proximity gives a weaker basis for prediction [1].

Wu et al. [1] used a distance-weighted LST feature in a random forest to reconstruct Landsat-derived temperatures in Wuhan. Their method first filled missing values with a random forest, then calculated an inverse-square-weighted temperature feature from that field. A second forest combined that feature with terrain, land cover and spectral variables, followed by a kriging correction of residuals. Their combined method outperformed the comparison forest and spline interpolation in their evaluation. The distance-weighted feature is a direct precedent for our design. Their result describes the performance of a pipeline that combines spatial information with several other data sources and modeling steps.

Other studies bring in temperature information from outside the target image. Wang et al. [2] combined nearby Landsat dates with hourly, 2 km all-sky LST from the Geostationary Operational Environmental Satellites (GOES) in a spatiotemporal random forest. The authors reported advantages for large gaps and for dates with substantial temperature change. Liu et al. [3] reconstructed daily temperatures in New York City, London and Hong Kong using Landsat 8 and 9, ERA5 reanalysis and Sentinel-2 reflectance. Their method combined a model of the annual temperature cycle with a Gaussian process that interpolated daily residuals, the differences between observed temperatures and the seasonal model. Their clear-sky test placed cloud shapes from other dates over observable pixels. This provides a close precedent for masking valid pixels in Hong Kong, with a different set of inputs and a different mask design.

## What masked observations can validate

Guo et al. [4] compared eight methods for all-weather Landsat-like LST using Landsat time series, daily all-weather MODIS data and ground measurements across three sites in China. Ground measurements give an independent reference for the all-weather target. By applying artificial masks, we can score predictions against the original satellite observations at the exact pixels we hide. Clouds also change the energy reaching the surface [3], so our scores quantify recovery of quality-screened clear-sky Landsat LST under artificial masking.

## This study’s contribution

These studies show how spatial features, additional dates and auxiliary sensors can help fill Landsat LST gaps [1]–[4]. For Hong Kong’s summer overpasses, we ask how much a learned model can improve on direct interpolation when only visible land temperatures from the target date are available for prediction. We compare IDW, ridge regression and random forest using the same neighborhood of visible Landsat 8 pixels. The IDW estimate serves as both a standalone baseline and a predictor for the learned models. Refitting the forest without that estimate tests what the feature contributes within the forest, while comparing the full forest with standalone IDW tests which approach predicts more accurately with the same observations.

Roberts et al. [5] show why validation should reflect the dependence in the data and the setting in which predictions will be used. Pixels on the same overpass date can share neighbors and acquisition conditions. We therefore tune models with date-grouped cross-validation and compare them on four held-out dates, using the same targets for each method. Square masks of 300 m and 600 m give two controlled gap sizes. We also report prediction coverage and stratify errors by distance to the nearest visible land pixel. This distance describes how far a particular prediction is from an observation, even when two pixels belong to gaps of the same nominal size.

On the four held-out dates, ridge regression and standalone IDW produced nearly identical date-averaged mean absolute errors. Adding IDW to the forest improved its accuracy on each date, and standalone IDW had lower error than the full forest on all four dates. Among the well-sampled distance bands within 600 m gaps, IDW error rose with distance from visible land. Together, these results show why a strong interpolation baseline and a breakdown by gap geometry matter when assessing same-date reconstruction for Hong Kong.

## References

[1] Z. Wu, H. Teng, H. Chen, L. Han, and L. Chen, “Reconstruction of Gap-Free Land Surface Temperature at a 100 m Spatial Resolution from Multidimensional Data: A Case in Wuhan, China,” Sensors, vol. 23, no. 2, Art. no. 913, 2023, doi: 10.3390/s23020913.

[2] Q. Wang, Y. Tang, X. Tong, and P. M. Atkinson, “Filling gaps in cloudy Landsat LST product by spatial-temporal fusion of multi-scale data,” Remote Sens. Environ., vol. 306, Art. no. 114142, 2024, doi: 10.1016/j.rse.2024.114142.

[3] S. Liu, S. Wang, and L. Zhang, “Daily Land Surface Temperature Reconstruction in Landsat Cross-Track Areas Using Deep Ensemble Learning With Uncertainty Quantification,” IEEE Trans. Geosci. Remote Sens., vol. 63, Art. no. 5011018, 2025, doi: 10.1109/TGRS.2025.3643985.

[4] J. Guo, J. Quan, W. Zhan, and Z. Wen, “Comparison of gap-filling methods for generating landsat-like land surface temperatures under all-weather conditions,” ISPRS J. Photogramm. Remote Sens., vol. 225, pp. 113–130, 2025, doi: 10.1016/j.isprsjprs.2025.04.029.

[5] D. R. Roberts et al., “Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure,” Ecography, vol. 40, no. 8, pp. 913–929, 2017, doi: 10.1111/ecog.02881.

## 文献笔记

正文采用 IEEE 顺序编号。合并进团队报告时，按全文首次引用顺序更新编号。

[1] Wu 等（2023）｜距离加权温度作为森林特征

看第 2.3.3 节和讨论。武汉研究先补值再构造反距离平方加权特征，还加入地形、土地覆盖和光谱变量，并用克里金修正残差。我们的两个配对比较分别检验 IDW 对森林的增量价值，以及完整森林相对单独 IDW 的表现。 来源

[2] Wang 等（2024）｜跨日期、跨传感器的随机森林

看摘要与 Experiments。其随机森林借助相邻日期的 Landsat 及逐小时、2 km 的全天候 GOES 温度，作者报告该方法尤其有利于大缺口和温度变化较大的情形。我们的比较固定目标日可见邻域，检验由同一份输入学出来的模型能带来多少增益。 来源

[3] Liu 等（2025）｜最接近的香港研究

看第 V-B、VI-C 节。研究用 Landsat 8/9、ERA5 和 Sentinel-2 做逐日重构，并把其他日期的真实云形移到晴空影像上。我们的方形遮挡让尺寸可控，并按距可见陆地的距离报告误差。两项研究的输入、日期和遮挡形状不同，误差适合结合各自设定解读。 来源

[4] Guo 等（2025）｜全天候重构的验证参照

看摘要与 Methodology。研究用全天候 MODIS 辅助比较八种方法，并以可用的 Landsat 像元和地面温度评估。我们的评分参照是遮挡前的 Landsat 温度，所支持的结论是晴空产品恢复精度。 来源

[5] Roberts 等（2017）｜为什么按日期分组

看摘要与交叉验证设计建议。对有关联的数据，划分应反映实际预测任务。我们按过境日期划分开发和测试，以评估模型应用到香港另一次过境时的表现。 来源

项目结果核对

四个测试日的等权平均 MAE 为 IDW 1.210°C、岭回归 1.208°C、完整森林 1.250°C、去掉 IDW 的森林 1.280°C。岭回归较 IDW 两天误差较低、两天较高。在 600 m 缺口中，覆盖全部四个测试日的前四个距离组，IDW 的 MAE 由 0.583°C 升至 2.152°C。这些数字可用于 Results，正文末段保留与文献对照有关的概括。
