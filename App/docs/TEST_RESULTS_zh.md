# 软件发布与项目归档

## 一个项目一份记录

可在 Windows 命令提示符中为每个项目分别设置独立结果目录，然后从同一窗口启动程序。每个窗口只指定一个项目。

    set "MOBILIS_RESULTS=D:\MobilisProjects\Study01"
    Tools\MobilisCLI.bat film-design D:\Study01\manifest.csv --out D:\Study01\reports

未设置时，源码版默认写到软件目录的 Test_Results，单独安装的 wheel 默认写到用户主目录下的 Mobilis/Test_Results。每次独立建目录，按 UTC 时间、任务类型与随机编号命名。手工指定的 --out 路径仍会正常写入。

原始轨迹、量化输出和缓存不会自动随结果导出，需按项目另行保管。生成的 JSON 或日志仍可能含输入信息，研究资料分享前请复核。两个打包命令都不会上传文件。
