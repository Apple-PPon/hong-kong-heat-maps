# 在 GitHub 上维护这个项目

## 找到要改的文件

仓库首页的介绍在 `README.md`，英文博客在 `index.html`，项目演示和报告在 `materials/`，模型参数在 `config/`。修改数字时，请同时核对 `results/` 中的对应 CSV。修改博客后，下载项目并解压，双击 `index.html` 可查看实际效果。

## 自己修改一段文字

1. 在仓库的 **Code** 页打开文件，例如 `README.md`。点右上角铅笔 **Edit this file**。
2. 修改文字，点 **Preview** 查看 Markdown 排版。点 **Commit changes…**，用一句话说明修改，例如 `Clarify how test dates are weighted`。
3. 选择 **Create a new branch for this commit and start a pull request**。分支可以叫 `clarify-test-dates`。提交后点 **Create pull request**，写明改了什么。拉取请求（Pull Request，简称 PR）会把这个分支与 `main` 主分支进行比较。
4. 打开 **Files changed** 看实际差异。确认后回到 **Conversation**，点 **Merge pull request → Confirm merge**，修改就进入主分支。

[GitHub 官方文件编辑说明](https://docs.github.com/en/repositories/working-with-files/managing-files/editing-files)

## 同学要怎样参与

对私人仓库，在 **Settings → Collaborators → Add people** 邀请同学的 GitHub 用户名。同学接受邀请后可以从新分支发起 PR。只有想讨论一个想法时，可以在已启用的 **Issues** 中点 **New issue**，写清要改哪个文件、为什么改以及希望改成什么。

[邀请合作者](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/repository-access-and-collaboration/inviting-collaborators-to-a-personal-repository)

| 同学发来了什么 | 你怎么处理 | 实际结果 |
| --- | --- | --- |
| 一个 PR | 点 **Pull requests** 打开它，在 **Files changed** 检查绿色新增和红色删除。满意后回 **Conversation**，点 **Merge pull request → Confirm merge**。 | 整个 PR 的改动进入主分支。 |
| 你的 PR 里某一行的具体建议 | 找到带代码差异的建议框，点 **Commit suggestion** 并确认。可以用 **Add suggestion to batch** 一起应用多条。 | 建议先变成当前 PR 分支上的一次提交。之后合并 PR 才会更新主分支。 |
| 需要进一步修改 | 打开 **Files changed**，在具体行旁留言，再提交 **Request changes** 审阅。 | 作者继续向同一分支提交，该 PR 会自动更新。 |
| 一条普通评论或 Issue | 回复讨论；认可后在分支上实际编辑文件并发起 PR。 | 讨论会留下记录，文件内容由提交更新。 |

[应用逐行建议](https://docs.github.com/en/pull-requests/how-tos/review-pull-requests/incorporating-feedback-in-your-pull-request) · [合并 PR](https://docs.github.com/en/pull-requests/how-tos/merge-and-close-pull-requests/merging-a-pull-request)

## 文档、数据与本机备份

- 修改 Word 或 PowerPoint 时，先下载原文件，在本机编辑，再切到工作分支用 **Add file → Upload files** 上传同名文件。请把同步更新的 PDF 一起提交，让读者能直接预览。
- 数据获取方式写在 [数据来源页](docs/data-and-reproduction.md)。提交变更前看 **Files changed**。只分享来源、代码和汇总统计。原始影像、边界文件、逐像元输出、含这些地图的截图和旧课程压缩包请留在本机。网页上传时也要自行核对所选文件。
- 在自己的电脑上，点 **Code → Download ZIP** 可以保存主分支当前版本。需要持续同步或找回历史版本时，用 GitHub Desktop 的 **File → Clone repository** 克隆一次，之后使用 **Fetch origin / Pull origin** 获取更新。
