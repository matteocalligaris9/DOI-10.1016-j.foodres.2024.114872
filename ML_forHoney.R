
#Load all the packages
library(pheatmap)
library(factoextra)
library(Boruta)
library(tree)
library(caret)
library(ggplot2)

#We selected the differentially expressed proteins between Sicula and Ligustica honey
#In columns we have protein LFQ intensity
#In rows we have the samples
#In HoneyType column we have the bee that produce the honey
#In Botanical.Origin we have the region where they have been produced

Honey_Proteomic.signature <- read.delim2("Honey_Proteomic signature.txt", row.names=1)

heatmap<-Honey_Proteomic.signature

#Set the labels
labels<-c("Sicula", "Ligustica")
labels2<-c("Different", "Same")
group$HoneyType<-factor(heatmap$HoneyType, levels = labels)
group<-data.frame(group)
group$`Botanical Origin`<-factor(heatmap$Botanical.Origin, levels = labels2)
rownames(group) = rownames(heatmap)
ann_colors = list(
  HoneyType = c(Sicula = "red", Ligustica = "blue"),
  `Botanical Origin` = c(Same = "white", Different = "black"))

#Plot the graph
pheatmap(heatmap_AI, fontsize = 6, angle_col = 45, annotation_row = group, 
         annotation_colors = ann_colors)

#Set the labels for PCA plot
heatmap$HoneyType_full <- paste(heatmap$HoneyType, heatmap$Botanical.Origin, sep = " ")
labels3<-c("Ligustica Same", "Ligustica Different", "Sicula Same", "Sicula Different")
f<-factor(Heatmap$HoneyType_full, levels = labels3)

#Create a numeric df
heatmap_numeric <- heatmap[ , sapply(heatmap, is.numeric)]

#Do the PCA
res.pca <- prcomp(heatmap_numeric, scale = TRUE)

#Plot the PCA
fviz_pca_ind(res.pca,
             col.ind = f, # color by groups,
             repel = TRUE, 
             label = "none", 
             pointsize = 3, 
             pointshape = 16,) +
  scale_color_manual(name = "Groups", labels = labels3, values= c("red","orange", "blue", "cyan"))


#Perform the Boruta algorithm to check the most important proteins in our dataset

boruta.honey <- Boruta(HoneyType ~ ., data = heatmap, doTrace = 2, maxRuns = 500)

#Plot the results
par(mar=c(12, 4, 2, 2) + 0.1) #move margin of figure to put it into the plot screen
plot(boruta.honey, las = 2, cex.axis = 0.7, ann = FALSE, legend = TRUE)

#Select the features that have been passed the selection
heatmap_boruta = getSelectedAttributes(boruta.honey, withTentative =  F)
heatmap_boruta<-heatmap[,heatmap_boruta]
heatmap_boruta$HoneyType<-heatmap$HoneyType
Attributes = getSelectedAttributes(boruta.honey, withTentative =  F)

#Create a df with importance ordered by rank
AttributesImportance<-attStats(boruta.honey)
Attributes_value<-AttributesImportance[Attributes,"meanImp"]
ImportantFeature<-as.data.frame(list(Attributes, Attributes_value))
colnames(ImportantFeature)<-c("Feature", "meanImp")
order <-order(ImportantFeature$meanImp, decreasing = T)

#Next, to further reduce the number of candidate protein classifiers to those with a highest 
#predicted capability to distinguish between sicula and ligustica honey, we iteratively added 
#important proteins, according to the Boruta algorithm, to a Random Forest ensemble method.

#Subset the samples in train (66%) and test set (33%) and create a RandomForest model that might
#evaluate the differences between the Honey Type.

NrTrainingSample<-round(length(heatmap_boruta$HoneyType)*0.66)
Results <- data.frame(matrix(ncol = 2, nrow = nrow(ImportantFeature)))
x <- c("Number of Features", "Accuracy")
colnames(Results) <- x

i=2

for (i in i:nrow(ImportantFeature)) {
  Results$`Number of Features`[i]<-i
  t<-order[1:i]
  heatmap_test<-heatmap_boruta[,t]
  heatmap_test$HoneyType<-heatmap_boruta$HoneyType
  set.seed(619)
  heatmap_test<-heatmap_test[sample(1:nrow(heatmap_test)),]
  train_data<-heatmap_test[1:NrTrainingSample,]
  test_data<-heatmap_test[-(1:NrTrainingSample),]
  
  model <- randomForest(HoneyType ~ . , data = train_data, ntree = 1000, mtry = i)
  prediction = predict(model, newdata=test_data, type="response")
  acc = confusionMatrix(test_data$HoneyType, prediction)$overall[1]
  Results$Accuracy[i]<-acc
}

Results

#Create df with the minimum number of best attributes 
#with the highest accuracy

t<-order[1:2]
heatmap_test<-heatmap_boruta[,t]
heatmap_test$HoneyType<-heatmap_boruta$HoneyType
set.seed(619)
heatmap_test<-heatmap_test[sample(1:nrow(heatmap_test)),]
train_data<-heatmap_test[1:NrTrainingSample,]
test_data<-heatmap_test[-(1:NrTrainingSample),]

#Create the final model with the training data

model <- randomForest(HoneyType ~ . , data = train_data, ntree = 1000, mtry = 2)

#Predict the HoneyType of the test data

prediction = predict(model, newdata=test_data, type="response")

#Calculate accuracy and plot the Confusion Matrix

acc = confusionMatrix(test_data$HoneyType, prediction)

plt <- as.data.frame(acc$table)
plt$Prediction <- factor(plt$Prediction, levels=rev(levels(plt$Prediction)))

ggplot(plt, aes(Prediction,Reference, fill= Freq)) +
  geom_tile() + geom_text(aes(label=Freq)) +
  scale_fill_gradient(low="white", high="#009194") +
  labs(x = "Reference",y = "Prediction") +
  scale_x_discrete(labels=c("Sicula", "Ligustica")) +
  scale_y_discrete(labels=c("Ligustica", "Sicula"))


#Do the final HeatMap and PCA with the selected attributes

#Prepare the dataframe with the information of honey type and origin
heatmap_pca<-heatmap_boruta[,t]
heatmap_pca$HoneyType<-heatmap_boruta$HoneyType
heatmap_pca$`Botanical Origin`<- heatmap$Botanical.Origin

groups <- data.frame(matrix(ncol = 2, nrow = nrow(heatmap_pca)))
y <- c("HoneyType", "Botanical Origin")
colnames(groups) <- y
groups$HoneyType<-factor(heatmap_pca$HoneyType, levels = labels)
groups$`Botanical Origin`<-factor(heatmap_pca$`Botanical Origin`, levels = labels2)
rownames(groups) = rownames(heatmap)

heatmap_pca<-heatmap_pca[,1:(ncol(heatmap_pca)-2)]


#Heatmap

pheatmap(heatmap_pca, fontsize = 6, angle_col = 45, annotation_row = groups, 
         annotation_colors = ann_colors)

#PCA

res.pca <- prcomp(heatmap_pca, scale = TRUE)
fviz_pca_ind(res.pca,
             col.ind = f, # color by groups,
             repel = TRUE, 
             label = "none", 
             pointsize = 3, 
             pointshape = 16,) +
  scale_color_manual(name = "Groups", labels = labels3, values= c("red","orange", "blue", "cyan"))
fviz_pca_var(res.pca, geom = c("point", "text"), repel = TRUE, title = "PCA variables")
fviz_eig(res.pca)
